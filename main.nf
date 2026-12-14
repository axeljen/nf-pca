nextflow.enable.dsl = 2

include { PREPARE_SAMPLES } from './modules/prepare_samples'
include { CRAM2BAM } from './modules/cram2bam'
include { INDEX_REFERENCE } from './modules/index_reference'
include { PREPARE_REGIONS } from './modules/prepare_regions'
include { ANGSD } from './modules/angsd'
include { CONCAT_BEAGLE } from './modules/concat_beagle'
include { PCANGSD } from './modules/pcangsd'
include { VCF_TO_PLINK } from './modules/vcf_to_plink'
include { PLINK_PRUNE } from './modules/plink_prune'
include { PLINK_PCA } from './modules/plink_pca'
include { PLOT_PCA } from './modules/plot_pca'

workflow {
    main:
    def published_samples = Channel.empty()
    def published_reference = Channel.empty()
    def published_chunks = Channel.empty()
    def published_angsd = Channel.empty()
    def published_pcangsd = Channel.empty()
    def published_plink = Channel.empty()
    def published_pca = Channel.empty()

    ['help', 'unique_only', 'remove_bad_reads', 'snps_only', 'ld_prune',
     'label_samples', 'allow_small_cohort'].each { name ->
        if (!(params[name].toString() in ['true', 'false']))
            error "--${name} must be true or false."
    }
    if (params.help.toString().toBoolean()) {
        log.info """
        nf-pca: BAM/CRAM -> ANGSD -> PCAngsd, or VCF -> PLINK 2 -> PCA

        nextflow run main.nf --bamfiles bams.txt [--popfile populations.tsv]
        nextflow run main.nf --vcf cohort.vcf.gz [--popfile populations.tsv]

        Set container URLs in conf/containers.config before running.
        See README.md for input formats, filters, and outputs.
        """.stripIndent()
    } else {
        if ((!params.bamfiles && !params.vcf) || (params.bamfiles && params.vcf))
            error 'Specify exactly one of --bamfiles (a BAM list) or --vcf.'
        def numbers = [:]
        ['pca_components', 'angsd_gl', 'pcangsd_eig', 'min_mapq', 'min_baseq',
         'min_ind', 'ld_window', 'ld_step', 'min_dp', 'chr_set', 'chunk_size'].each { name ->
            def value = params[name].toString()
            if (!value.isInteger())
                error "--${name} must be an integer."
            numbers[name] = value.toInteger()
        }
        ['min_maf', 'max_missing', 'max_sample_missing', 'ld_r2', 'pcangsd_maf',
         'snp_pval', 'min_gq'].each { name ->
            def value = params[name].toString()
            if (!value.isBigDecimal())
                error "--${name} must be a finite number."
            numbers[name] = value.toBigDecimal()
        }
        if (numbers.pca_components < 2)
            error '--pca_components must be at least 2.'
        if (numbers.angsd_gl < 1 || numbers.angsd_gl > 2)
            error '--angsd_gl must be 1 (SAMtools) or 2 (GATK).'
        if (numbers.pcangsd_eig < 0)
            error '--pcangsd_eig must be nonnegative (0 selects automatically).'
        ['min_maf', 'max_missing', 'max_sample_missing', 'ld_r2', 'pcangsd_maf'].each { name ->
            if (numbers[name] < 0 || numbers[name] > (name.endsWith('maf') ? 0.5 : 1))
                error "Invalid --${name}: expected 0..${name.endsWith('maf') ? 0.5 : 1}."
        }
        if (numbers.snp_pval <= 0 || numbers.snp_pval > 1)
            error '--snp_pval must be > 0 and <= 1.'
        if (numbers.min_mapq < 0 || numbers.min_baseq < 0 || numbers.min_ind < 0)
            error '--min_mapq, --min_baseq, and --min_ind must be nonnegative.'
        if (numbers.ld_window < 1 || numbers.ld_step < 1 || numbers.ld_r2 <= 0)
            error '--ld_window and --ld_step must be positive, and --ld_r2 must be > 0.'
        if (numbers.min_gq < 0 || numbers.min_dp < 0 || numbers.chr_set < 1 || numbers.chr_set > 95)
            error '--min_gq and --min_dp must be nonnegative; --chr_set must be between 1 and 95.'

        def mode = params.bamfiles ? 'bam' : 'vcf'
        if (numbers.chunk_size < 0)
            error '--chunk_size must be nonnegative (0 disables chunking).'
        if (mode == 'vcf' && (params.genome || numbers.chunk_size > 0))
            error '--genome and --chunk_size apply only to BAM/CRAM input.'
        if (mode == 'bam' && numbers.chunk_size > 0 && !params.genome && !params.reference)
            error '--chunk_size requires --genome or --reference.'
        def source = file(params.bamfiles ?: params.vcf, checkIfExists: true)
        def populations = params.popfile ? file(params.popfile, checkIfExists: true) : []
        def bam_files = []
        if (mode == 'bam') {
            def rows = source.readLines().findAll { line ->
                line.trim() && !line.trim().startsWith('#')
            }.collect { line -> line.split('\t', -1).toList() }
            if (rows && rows[0] == ['sample', 'bam'])
                rows = rows.drop(1)
            bam_files = rows.collect { row ->
                if (!(row.size() in [1, 2]) || !row[-1] || !(row[-1].endsWith('.bam') || row[-1].endsWith('.cram')))
                    error 'BAM/CRAM list must contain a .bam or .cram path or sample<TAB>.bam/.cram path per line.'
                def bam = row[-1]
                file(bam.startsWith('/') ? bam : source.parent.resolve(bam), checkIfExists: true)
            }
        }
        PREPARE_SAMPLES(source, mode, source.parent.toString(), populations, bam_files)
        published_samples = PREPARE_SAMPLES.out.samples

        if (mode == 'bam') {
            def reference = []
            def reference_indexes = []
            def reference_genome = []
            if (params.reference) {
                def fasta = file(params.reference, checkIfExists: true)
                def reference_files = [fasta]
                ['fai', 'gzi'].each { suffix ->
                    def index = file("${params.reference}.${suffix}")
                    if (index.exists())
                        reference_files.add(index)
                }
                INDEX_REFERENCE(tuple(fasta.name, reference_files))
                reference = INDEX_REFERENCE.out.fasta.first()
                reference_indexes = INDEX_REFERENCE.out.indexes.first()
                reference_genome = INDEX_REFERENCE.out.genome_file.first()
                published_reference = INDEX_REFERENCE.out.genome_file
            }
            def chunks = Channel.value(tuple(0, ''))
            def selected_regions = []
            if (params.genome || params.reference) {
                def genome = params.genome ? file(params.genome, checkIfExists: true) : reference_genome
                PREPARE_REGIONS(genome, reference_genome)
                chunks = PREPARE_REGIONS.out.chunks.splitCsv(sep: '\t').map { row ->
                    tuple(row[0].toInteger(), row[1])
                }
                selected_regions = PREPARE_REGIONS.out.regions.first()
            }
            def alignments = PREPARE_SAMPLES.out.bams.flatMap { selection ->
                def rows = selection.readLines().findAll { line -> line }.collect { line ->
                    line.split('\t', -1)
                }
                // Carry the input position through conversion to preserve PCA sample order.
                rows.withIndex().collect { row, position ->
                    tuple(position, file(row[1], checkIfExists: true))
                }
            }.branch {
                cram: it[1].name.endsWith('.cram')
                bam: true
            }
            def cram_inputs = alignments.cram.map { position, cram ->
                if (!params.reference)
                    error '--reference (a reference FASTA) is required for CRAM input.'
                tuple(position, cram)
            }
            CRAM2BAM(cram_inputs, reference, reference_indexes)
            def bam_indexes = alignments.bam.map { position, bam ->
                def index = file("${bam}.bai")
                if (!index.exists())
                    index = file(bam.toString().replaceFirst(/\.bam$/, '.bai'))
                tuple(position, bam, index.exists() ? index : [])
            }
            def bam_inputs = bam_indexes.mix(CRAM2BAM.out.bam).collect(flat: false).map { entries ->
                def ordered = entries.sort { a, b -> a[0] <=> b[0] }
                def indexes = ordered.collect { it[2] }
                tuple(ordered.collect { it[1] }, indexes.findAll { it },
                      indexes.collect { it ? true : false })
            }
            ANGSD(chunks, bam_inputs, selected_regions)
            published_chunks = ANGSD.out.tables
            def tables = ANGSD.out.tables.collect(flat: false).map { entries ->
                def ordered = entries.sort { a, b -> a[0] <=> b[0] }
                tuple(ordered.collect { it[1] }, ordered.collect { it[2] })
            }
            CONCAT_BEAGLE(tables)
            published_angsd = CONCAT_BEAGLE.out.beagle.mix(CONCAT_BEAGLE.out.frequencies)
            PCANGSD(CONCAT_BEAGLE.out.beagle)
            published_pcangsd = PCANGSD.out.covariance
            PLOT_PCA(PCANGSD.out.covariance, [], PREPARE_SAMPLES.out.samples, 'pcangsd')
        } else {
            if (params.allow_small_cohort.toString().toBoolean())
                log.warn 'PLINK small-cohort guards disabled: allele frequencies and LD may be unreliable.'
            VCF_TO_PLINK(source, PREPARE_SAMPLES.out.keep)
            if (params.ld_prune.toString().toBoolean()) {
                PLINK_PRUNE(VCF_TO_PLINK.out.dataset)
                published_plink = PLINK_PRUNE.out.variants
                PLINK_PCA(VCF_TO_PLINK.out.dataset, PLINK_PRUNE.out.variants)
            } else {
                PLINK_PCA(VCF_TO_PLINK.out.dataset, [])
            }
            published_plink = published_plink.mix(
                VCF_TO_PLINK.out.dataset, PLINK_PCA.out.eigenvectors, PLINK_PCA.out.eigenvalues)
            PLOT_PCA(PLINK_PCA.out.eigenvectors, PLINK_PCA.out.eigenvalues,
                     PREPARE_SAMPLES.out.samples, 'plink')
        }
        published_pca = PLOT_PCA.out.files
    }

    publish:
    samples = published_samples
    reference_genome = published_reference
    angsd_chunks = published_chunks
    angsd = published_angsd
    pcangsd = published_pcangsd
    plink = published_plink
    pca = published_pca
}

output {
    samples {
        path 'samples'
    }
    reference_genome {
        path 'reference'
    }
    angsd_chunks {
        path { chunk, beagle, frequencies -> "angsd/chunks/${chunk}" }
    }
    angsd {
        path 'angsd'
    }
    pcangsd {
        path 'pcangsd'
    }
    plink {
        path 'plink'
    }
    pca {
        path 'pca'
    }
}

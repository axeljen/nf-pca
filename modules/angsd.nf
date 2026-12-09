process ANGSD {
    publishDir "${params.outdir}/angsd", mode: 'copy', pattern: 'angsd.*'

    input:
    tuple path(bams, stageAs: 'bams??/*'), path(indexes, stageAs: 'indexes??/*')

    output:
    path 'angsd.beagle.gz', emit: beagle
    path 'angsd.mafs.gz', emit: frequencies

    script:
    def bam_list = bams instanceof List ? bams : [bams]
    def index_list = indexes instanceof List ? indexes : [indexes]
    def requested_min_ind = params.min_ind.toString().toInteger()
    def min_ind = requested_min_ind == 0 ? bam_list.size() : requested_min_ind
    if (min_ind > bam_list.size())
        error "--min_ind (${min_ind}) exceeds selected sample count (${bam_list.size()})."
    def links = bam_list.indices.collect { i ->
        "ln -s \"\$(readlink -f '${index_list[i]}')\" '${bam_list[i]}.bai'"
    }.join('\n')
    """
    ${links}
    printf '%s\\n' ${bam_list.collect { bam -> "'${bam}'" }.join(' ')} > bamlist.txt
    angsd -bam bamlist.txt -out angsd -P ${task.cpus} \\
        -GL ${params.angsd_gl} -doGlf 2 -doMajorMinor 1 -doMaf 1 \\
        -minMapQ ${params.min_mapq} -minQ ${params.min_baseq} \\
        -minInd ${min_ind} -minMaf ${params.min_maf} -SNP_pval ${params.snp_pval} \\
        -uniqueOnly ${params.unique_only.toString().toBoolean() ? 1 : 0} \\
        -remove_bads ${params.remove_bad_reads.toString().toBoolean() ? 1 : 0}
    python3 -c "import gzip, sys; f = gzip.open('angsd.beagle.gz', 'rt'); header = next(f, None); site = next(f, None); sys.exit(0 if header and site else 'ANGSD produced no sites; check BAMs and filters')"
    """
}

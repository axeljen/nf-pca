process VCF_TO_PLINK {
    publishDir "${params.outdir}/plink", mode: 'copy', pattern: 'filtered.*'

    input:
    path vcf, stageAs: 'input/*'
    path keep

    output:
    tuple path('filtered.pgen'), path('filtered.pvar'), path('filtered.psam'), emit: dataset

    script:
    def genotype_filters = [
        params.min_gq.toString().toBigDecimal() > 0 ? "--vcf-min-gq ${params.min_gq}" : '',
        params.min_dp.toString().toInteger() > 0 ? "--vcf-min-dp ${params.min_dp}" : ''
    ].join(' ')
    def chromosomes = params.chromosomes ? "--chr '${params.chromosomes}'" : '--autosome'
    """
    plink2 --vcf '${vcf}' --const-fid 0 --keep '${keep}' \\
        --chr-set ${params.chr_set} --allow-extra-chr ${chromosomes} \\
        --min-alleles 2 --max-alleles 2 ${params.snps_only.toString().toBoolean() ? '--snps-only just-acgt' : ''} \\
        ${genotype_filters} --maf ${params.min_maf} \\
        --geno ${params.max_missing} --mind ${params.max_sample_missing} \\
        --set-all-var-ids '@:#:\$r:\$a' --new-id-max-allele-len 1000 error \\
        --make-pgen --out filtered --threads ${task.cpus} \\
        --memory ${task.memory.toMega()}
    """
}

process PLINK_PCA {
    publishDir "${params.outdir}/plink", mode: 'copy', pattern: 'pca.*'

    input:
    tuple path(pgen), path(pvar), path(psam)
    path variants

    output:
    path 'pca.eigenvec', emit: eigenvectors
    path 'pca.eigenval', emit: eigenvalues

    script:
    def extract = variants ? "--extract '${variants}'" : ''
    """
    samples=\$(awk '!/^#/ {n++} END {print n+0}' '${psam}')
    if (( samples < 3 )); then
        echo 'PCA requires at least three samples after filtering' >&2
        exit 1
    fi
    components=${params.pca_components}
    if (( components >= samples )); then components=\$((samples - 1)); fi
    plink2 --pfile filtered --chr-set ${params.chr_set} --allow-extra-chr \\
        ${extract} --pca "\$components" --out pca \\
        ${params.allow_small_cohort.toString().toBoolean() ? '--bad-freqs' : ''} \\
        --threads ${task.cpus} --memory ${task.memory.toMega()}
    """
}

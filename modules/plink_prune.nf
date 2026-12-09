process PLINK_PRUNE {
    publishDir "${params.outdir}/plink", mode: 'copy', pattern: 'pruned.*'

    input:
    tuple path(pgen), path(pvar), path(psam)

    output:
    path 'pruned.prune.in', emit: variants

    script:
    """
    plink2 --pfile filtered --chr-set ${params.chr_set} --allow-extra-chr \\
        --indep-pairwise ${params.ld_window} ${params.ld_step} ${params.ld_r2} \\
        ${params.allow_small_cohort.toString().toBoolean() ? '--bad-ld' : ''} \\
        --out pruned --threads ${task.cpus} --memory ${task.memory.toMega()}
    test -s pruned.prune.in || { echo 'No variants remain after LD pruning' >&2; exit 1; }
    """
}

process PCANGSD {
    publishDir "${params.outdir}/pcangsd", mode: 'copy', pattern: 'pcangsd.*'

    input:
    path beagle

    output:
    path 'pcangsd.cov', emit: covariance

    script:
    """
    pcangsd --beagle '${beagle}' --out pcangsd \\
        --threads ${task.cpus} --maf ${params.pcangsd_maf} --eig ${params.pcangsd_eig}
    """
}

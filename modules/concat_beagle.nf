process CONCAT_BEAGLE {
    publishDir "${params.outdir}/angsd", mode: 'copy', pattern: 'angsd.*'

    input:
    tuple path(beagles, stageAs: 'chunks??/*'), path(frequencies, stageAs: 'frequencies??/*')

    output:
    path 'angsd.beagle.gz', emit: beagle
    path 'angsd.mafs.gz', emit: frequencies

    script:
    def beagle_list = beagles instanceof List ? beagles : [beagles]
    def frequency_list = frequencies instanceof List ? frequencies : [frequencies]
    """
    python3 ${projectDir}/bin/merge_angsd.py \\
        --beagles ${beagle_list.collect { "'${it}'" }.join(' ')} \\
        --frequencies ${frequency_list.collect { "'${it}'" }.join(' ')}
    """
}

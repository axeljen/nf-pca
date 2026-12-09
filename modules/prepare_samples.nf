process PREPARE_SAMPLES {
    publishDir "${params.outdir}/samples", mode: 'copy', pattern: 'samples.tsv'

    input:
    path source, stageAs: 'input/*'
    val mode
    val bam_base_dir
    path popfile, stageAs: 'population/*'
    path bam_files, stageAs: 'bams??/*'

    output:
    path 'samples.tsv', emit: samples
    path 'keep.txt', emit: keep
    path 'selected_bams.tsv', emit: bams

    script:
    def population_arg = popfile ? "--popfile '${popfile}'" : ''
    def bam_list = bam_files instanceof List ? bam_files : [bam_files]
    def staged_bams = bam_list.collect { bam -> "'${bam}'" }.join(' ')
    def source_arg = mode == 'bam' ?
        "--bam-list '${source}' --bam-base-dir '${bam_base_dir}' --staged-bams ${staged_bams}" :
        '--sample-list available_samples.txt'
    """
    ${mode == 'vcf' ? "bcftools query -l '${source}' > available_samples.txt" : ''}
    prepare_samples.py \\
        ${source_arg} ${population_arg}
    """
}

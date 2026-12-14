process ANGSD {
    tag "$chunk"

    input:
    tuple val(chunk), val(region)
    tuple path(bams, stageAs: 'bams??/*'), path(indexes, stageAs: 'indexes??/*'), val(has_index)
    path selected_regions

    output:
    tuple val(chunk), path('angsd.beagle.gz'), path('angsd.mafs.gz'), emit: tables

    script:
    def bam_list = bams instanceof List ? bams : [bams]
    def index_list = indexes instanceof List ? indexes : [indexes]
    def requested_min_ind = params.min_ind.toString().toInteger()
    def min_ind = requested_min_ind == 0 ? bam_list.size() : requested_min_ind
    if (min_ind > bam_list.size())
        error "--min_ind (${min_ind}) exceeds selected sample count (${bam_list.size()})."
    def available_indexes = index_list.iterator()
    def prepare_indexes = bam_list.indices.collect { i ->
        if (has_index[i]) {
            def index = available_indexes.next()
            "ln -s \"\$(readlink -f '${index}')\" '${bam_list[i]}.bai'"
        } else {
            "samtools index -@ ${task.cpus} '${bam_list[i]}' '${bam_list[i]}.bai'"
        }
    }.join('\n')
    def quoted_region = region.replace("'", "'\"'\"'")
    def region_arg = region == 'all' ? "-rf '${selected_regions}'" : (region ? "-r '${quoted_region}'" : '')
    """
    ${prepare_indexes}
    printf '%s\\n' ${bam_list.collect { bam -> "'${bam}'" }.join(' ')} > bamlist.txt
    angsd -bam bamlist.txt -out angsd -P ${task.cpus} ${region_arg} \\
        -GL ${params.angsd_gl} -doGlf 2 -doMajorMinor 1 -doMaf 1 \\
        -minMapQ ${params.min_mapq} -minQ ${params.min_baseq} \\
        -minInd ${min_ind} -minMaf ${params.min_maf} -SNP_pval ${params.snp_pval} \\
        -uniqueOnly ${params.unique_only.toString().toBoolean() ? 1 : 0} \\
        -remove_bads ${params.remove_bad_reads.toString().toBoolean() ? 1 : 0}
    """
}

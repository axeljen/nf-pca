process PREPARE_REGIONS {
    input:
    path genome, stageAs: 'selection/genome.txt'
    path reference_genome, stageAs: 'reference/genome.txt'

    output:
    path 'regions.tsv', emit: chunks
    path 'selected.regions', emit: regions

    script:
    def reference_arg = reference_genome ? "--reference-genome '${reference_genome}'" : ''
    """
    python3 ${projectDir}/bin/prepare_regions.py --genome '${genome}' \\
        --chunk-size ${params.chunk_size} ${reference_arg}
    """
}

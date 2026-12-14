process INDEX_REFERENCE {
    tag "$reference_name"
    label "small"
    publishDir "${params.outdir}/reference", mode: 'copy', pattern: 'genome.txt'

    input:
    tuple val(reference_name), path(reference_files)

    output:
    path "${reference_name}", includeInputs: true, emit: fasta
    path "${reference_name}.{fai,gzi}", includeInputs: true, emit: indexes
    path "genome.txt",                  emit: genome_file

    script:
    def files = reference_files instanceof List ? reference_files : [reference_files]
    def reference = files.find { it.name == reference_name }
    def compressed = reference_name.endsWith('.gz')
    """
    if [[ ! -f '${reference}.fai' ]] || [[ '${compressed}' == true && ! -f '${reference}.gzi' ]]; then
        rm -f '${reference}.fai' '${reference}.gzi'
        samtools faidx '${reference}'
    fi
    cut -f1,2 '${reference}.fai' > genome.txt
    """
}
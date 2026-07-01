process NANOQ {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/nanoq", mode: params.publish_dir_mode,
        pattern: "*.json"

    conda 'bioconda::nanoq=0.10.0'
    container 'quay.io/biocontainers/nanoq:0.10.0--h031d066_1'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*_filtered.fastq.gz'), emit: reads
    tuple val(meta), path('*.json'),              emit: stats
    path 'versions.yml',                          emit: versions

    script:
    """
    nanoq \\
        --input ${reads} \\
        --output ${meta.id}_filtered.fastq.gz \\
        --min-len ${params.min_read_length} \\
        --min-qual 7 \\
        --json \\
        2>&1 | tee ${meta.id}_nanoq.json

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        nanoq: \$( nanoq --version )
    VERSIONS
    """
}

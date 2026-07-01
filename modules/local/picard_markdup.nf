process PICARD_MARKDUP {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/picard", mode: params.publish_dir_mode,
        pattern: "*_metrics.txt"

    conda 'bioconda::picard=3.3.0'
    container 'quay.io/biocontainers/picard:3.3.0--hdfd78af_0'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path('*.dedup.bam'), path('*.dedup.bam.bai'), path(reference), emit: bam
    tuple val(meta), path('*_metrics.txt'),                                           emit: metrics
    path 'versions.yml',                                                              emit: versions

    script:
    """
    picard MarkDuplicates \\
        -I ${bam} \\
        -O ${meta.id}.dedup.bam \\
        -M ${meta.id}_markdup_metrics.txt \\
        --REMOVE_DUPLICATES false \\
        --CREATE_INDEX true \\
        --VALIDATION_STRINGENCY LENIENT \\
        2>&1

    samtools index ${meta.id}.dedup.bam

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        picard: \$( picard MarkDuplicates --version 2>&1 | grep -oP '[\\.0-9]+' | head -1 )
    VERSIONS
    """
}

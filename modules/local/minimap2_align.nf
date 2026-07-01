process MINIMAP2_ALIGN {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/minimap2", mode: params.publish_dir_mode,
        pattern: "*.flagstat"

    conda 'bioconda::minimap2=2.28 bioconda::samtools=1.21'
    container 'quay.io/biocontainers/minimap2:2.28--he4a0461_0'

    input:
    tuple val(meta), path(reads), path(reference)

    output:
    tuple val(meta), path('*.bam'), path(reference), emit: bam
    tuple val(meta), path('*.flagstat'),              emit: flagstat
    path 'versions.yml',                              emit: versions

    script:
    """
    minimap2 \\
        -ax map-ont \\
        -t ${task.cpus} \\
        --secondary no \\
        -R "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ONT" \\
        ${reference} ${reads} \\
        | samtools view -bS -F 4 \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam

    samtools index ${meta.id}.bam
    samtools flagstat ${meta.id}.bam > ${meta.id}.flagstat

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        minimap2: \$( minimap2 --version )
        samtools: \$( samtools --version | head -1 | sed 's/samtools //' )
    VERSIONS
    """
}

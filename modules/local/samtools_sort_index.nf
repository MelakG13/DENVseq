process SAMTOOLS_SORT_INDEX {
    tag "${meta.id}"
    label 'process_medium'

    conda 'bioconda::samtools=1.21'
    container 'quay.io/biocontainers/samtools:1.21--h50ea8bc_0'

    input:
    tuple val(meta), path(bam), path(reference)

    output:
    tuple val(meta), path('*.sorted.bam'), path('*.sorted.bam.bai'), path(reference), emit: bam
    path 'versions.yml', emit: versions

    script:
    """
    samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam ${bam}
    samtools index ${meta.id}.sorted.bam

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        samtools: \$( samtools --version | head -1 | sed 's/samtools //' )
    VERSIONS
    """
}

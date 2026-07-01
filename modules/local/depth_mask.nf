process DEPTH_MASK {
    tag "${meta.id}"
    label 'process_low'

    conda 'bioconda::bedtools=2.31.1 bioconda::samtools=1.21'
    container 'quay.io/biocontainers/bedtools:2.31.1--hf5e1c6e_1'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path('*.mask.bed'), emit: bed
    path 'versions.yml',                 emit: versions

    script:
    """
    # Identify positions below min_depth → produce BED for masking
    samtools depth -a -d 0 ${bam} \\
        | awk -v d=${params.consensus_min_depth} \\
              'BEGIN{OFS="\t"} \$3<d {print \$1, \$2-1, \$2}' \\
        > ${meta.id}.mask.bed

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        samtools: \$( samtools --version | head -1 | sed 's/samtools //' )
        bedtools: \$( bedtools --version | sed 's/bedtools v//' )
    VERSIONS
    """
}

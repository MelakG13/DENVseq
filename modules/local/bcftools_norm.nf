process BCFTOOLS_NORM {
    tag "${meta.id}"
    label 'process_low'

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h8b25389_0'

    input:
    tuple val(meta), path(vcf), path(reference)

    output:
    tuple val(meta), path('*.norm.vcf.gz'), path(reference), emit: vcf
    path 'versions.yml',                                     emit: versions

    script:
    """
    bcftools norm \\
        --fasta-ref ${reference} \\
        --multiallelics - \\
        ${vcf} \\
        | bcftools view -O z -o ${meta.id}.norm.vcf.gz

    bcftools index ${meta.id}.norm.vcf.gz

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$( bcftools --version | head -1 | sed 's/bcftools //' )
    VERSIONS
    """
}

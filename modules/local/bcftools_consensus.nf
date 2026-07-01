process BCFTOOLS_CONSENSUS {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/consensus", mode: params.publish_dir_mode

    conda 'bioconda::bcftools=1.21 bioconda::bedtools=2.31.1'
    container 'quay.io/biocontainers/bcftools:1.21--h8b25389_0'

    input:
    tuple val(meta), path(vcf), path(mask_bed), path(reference)

    output:
    tuple val(meta), path('*_consensus.fasta'), emit: fasta
    path 'versions.yml',                        emit: versions

    script:
    """
    # Apply variants and mask low-coverage positions
    bcftools consensus \\
        --fasta-ref ${reference} \\
        --mask ${mask_bed} \\
        --mask-with ${params.mask_char} \\
        ${vcf} \\
        > ${meta.id}_consensus.fasta

    # Rename FASTA header
    sed -i "s/^>.*/>${meta.id} ${meta.serotype ?: 'DENV'} consensus/" \\
        ${meta.id}_consensus.fasta

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$( bcftools --version | head -1 | sed 's/bcftools //' )
    VERSIONS
    """
}

process VCF_FILTER_MASK {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/vcf", mode: params.publish_dir_mode

    conda 'bioconda::bcftools=1.21'
    container 'quay.io/biocontainers/bcftools:1.21--h8b25389_0'

    input:
    tuple val(meta), path(vcf), path(reference)

    output:
    tuple val(meta), path('*.pass.vcf.gz'), path(reference), emit: vcf
    tuple val(meta), path('*.fail.vcf'),                     emit: fail_vcf
    path 'versions.yml',                                     emit: versions

    script:
    def min_qual = params.min_variant_qual_c3 ?: 7
    def min_af   = params.min_mask_freq_c3    ?: 0.3
    """
    # Decompress if needed
    bcftools view ${vcf} -o all.vcf

    # Filter PASS variants
    bcftools filter \\
        --include 'QUAL>=${min_qual} && INFO/AF[0]>=${min_af}' \\
        all.vcf \\
        | bcftools view -O z -o ${meta.id}.pass.vcf.gz

    bcftools index ${meta.id}.pass.vcf.gz

    # Capture failing variants for masking
    bcftools filter \\
        --exclude 'QUAL>=${min_qual} && INFO/AF[0]>=${min_af}' \\
        all.vcf > ${meta.id}.fail.vcf

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$( bcftools --version | head -1 | sed 's/bcftools //' )
    VERSIONS
    """
}

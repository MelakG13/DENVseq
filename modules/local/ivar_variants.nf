process IVAR_VARIANTS {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/variants", mode: params.publish_dir_mode

    conda 'bioconda::ivar=1.4.3 bioconda::samtools=1.21'
    container 'quay.io/biocontainers/ivar:1.4.3--h720f80e_0'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path('*.tsv'), emit: tsv
    tuple val(meta), path('*.vcf'), emit: vcf
    path 'versions.yml',            emit: versions

    script:
    """
    samtools mpileup \\
        -aa -A -d 0 \\
        -Q ${params.min_base_qual} \\
        --reference ${reference} \\
        ${bam} \\
        | ivar variants \\
            -p ${meta.id}_variants \\
            -q ${params.min_base_qual} \\
            -t ${params.min_allele_freq} \\
            -m ${params.min_depth} \\
            -r ${reference} \\
        2>&1

    # Convert TSV to VCF
    python3 ${projectDir}/bin/ivar_tsv_to_vcf.py \\
        --tsv ${meta.id}_variants.tsv \\
        --ref ${reference} \\
        --sample ${meta.id} \\
        --output ${meta.id}_variants.vcf

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        ivar: \$( ivar version 2>&1 | grep -oP 'iVar version \\K[\\d.]+' )
        samtools: \$( samtools --version | head -1 | sed 's/samtools //' )
    VERSIONS
    """
}

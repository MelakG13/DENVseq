process IVAR_CONSENSUS {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/consensus", mode: params.publish_dir_mode

    conda 'bioconda::ivar=1.4.3 bioconda::samtools=1.21'
    container 'quay.io/biocontainers/ivar:1.4.3--h720f80e_0'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path('*_consensus.fasta'), emit: fasta
    path 'versions.yml',                        emit: versions

    script:
    """
    samtools mpileup \\
        -aa -A -d 0 \\
        -Q ${params.min_base_qual} \\
        --reference ${reference} \\
        ${bam} \\
        | ivar consensus \\
            -p ${meta.id}_consensus \\
            -q ${params.min_base_qual} \\
            -t ${params.consensus_min_freq} \\
            -m ${params.consensus_min_depth} \\
            -n ${params.mask_char} \\
        2>&1

    # Rename FASTA header to sample ID
    sed -i "s/^>.*/>${meta.id} ${meta.serotype ?: 'DENV'} consensus/" \\
        ${meta.id}_consensus.fa
    mv ${meta.id}_consensus.fa ${meta.id}_consensus.fasta

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        ivar: \$( ivar version 2>&1 | grep -oP 'iVar version \\K[\\d.]+' )
    VERSIONS
    """
}

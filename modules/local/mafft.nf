process MAFFT {
    tag "all_samples"
    label 'process_high'
    publishDir "${params.outdir}/phylogeny", mode: params.publish_dir_mode

    conda 'bioconda::mafft=7.526'
    container 'quay.io/biocontainers/mafft:7.526--h031d066_2'

    input:
    tuple path(sequences), path(context)

    output:
    path 'all_sequences.mafft.fasta', emit: aln
    path 'versions.yml',              emit: versions

    script:
    """
    cat ${sequences} ${context} > combined.fasta

    mafft \\
        --auto \\
        --thread ${task.cpus} \\
        --reorder \\
        --adjustdirection \\
        combined.fasta > all_sequences.mafft.fasta \\
        2>&1

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        mafft: \$( mafft --version 2>&1 | head -1 )
    VERSIONS
    """
}

process COLLECT_SEQUENCES {
    label 'process_single'
    publishDir "${params.outdir}/phylogeny", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::biopython=1.83'

    input:
    path consensus_fastas
    path genome_qc_jsons
    path references

    output:
    path 'all_sequences_combined.fasta', emit: fasta
    path 'sequence_manifest.tsv',        emit: manifest
    path 'versions.yml',                 emit: versions

    script:
    """
    python3 ${projectDir}/bin/collect_sequences.py \\
        --consensus-dir . \\
        --refs-dir . \\
        --qc-dir . \\
        --min-completeness ${params.min_completeness_phylogeny} \\
        --output-fasta all_sequences_combined.fasta \\
        --output-manifest sequence_manifest.tsv

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

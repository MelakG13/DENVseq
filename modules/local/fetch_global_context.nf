process FETCH_GLOBAL_CONTEXT {
    label 'process_single'
    publishDir "${params.outdir}/phylogeny", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::curl=8.7.1'

    input:
    path manifest

    output:
    path 'global_context_sequences.fasta', emit: fasta
    path 'versions.yml',                   emit: versions

    script:
    """
    python3 ${projectDir}/bin/fetch_global_context.py \\
        --manifest ${manifest} \\
        --n-per-serotype ${params.n_global_refs} \\
        --years-back ${params.context_years} \\
        --output global_context_sequences.fasta

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

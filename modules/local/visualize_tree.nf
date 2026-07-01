process VISUALIZE_TREE {
    label 'process_single'
    publishDir "${params.outdir}/phylogeny", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::biopython=1.83 conda-forge::matplotlib=3.8.3 conda-forge::plotly=5.20.0 conda-forge::pandas=2.2.1'

    input:
    path treefile
    path manifest
    path clade_tsvs

    output:
    path '*_tree.pdf',              emit: pdf
    path '*_tree.svg',              emit: svg
    path '*_tree_interactive.html', emit: html
    path 'versions.yml',            emit: versions

    script:
    """
    python3 ${projectDir}/bin/visualize_tree.py \\
        --treefile ${treefile} \\
        --manifest ${manifest} \\
        --clade-dir . \\
        --output-pdf all_samples_tree.pdf \\
        --output-svg all_samples_tree.svg \\
        --output-interactive all_samples_tree_interactive.html

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

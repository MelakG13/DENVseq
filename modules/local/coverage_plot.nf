process COVERAGE_PLOT {
    tag "${meta.id}"
    label 'process_single'
    publishDir "${params.outdir}/coverage", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::matplotlib=3.8.3 conda-forge::numpy=1.26.4'

    input:
    tuple val(meta), path(depth), path(serotype_json), path(variants_vcf)

    output:
    tuple val(meta), path('*.pdf'), emit: pdf
    tuple val(meta), path('*.png'), emit: png
    path 'versions.yml',            emit: versions

    script:
    """
    python3 ${projectDir}/bin/plot_coverage.py \\
        --depth ${depth} \\
        --serotype-json ${serotype_json} \\
        --sample ${meta.id} \\
        --output-pdf ${meta.id}_coverage.pdf \\
        --output-png ${meta.id}_coverage.png \\
        --min-depth ${params.consensus_min_depth} \\
        --preferred 100

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
        matplotlib: \$( python3 -c "import matplotlib; print(matplotlib.__version__)" )
    VERSIONS
    """
}

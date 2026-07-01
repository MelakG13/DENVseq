process GENOME_QC {
    tag "${meta.id}"
    label 'process_single'
    publishDir "${params.outdir}/genome_qc", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::biopython=1.83 conda-forge::numpy=1.26.4'

    input:
    tuple val(meta), path(fasta), path(cov_summary)

    output:
    tuple val(meta), path('*.genome_qc.json'), emit: json
    tuple val(meta), path('*.genome_qc.txt'),  emit: report
    path 'versions.yml',                       emit: versions

    script:
    """
    python3 ${projectDir}/bin/genome_quality_assessment.py \\
        --fasta ${fasta} \\
        --cov-summary ${cov_summary} \\
        --sample ${meta.id} \\
        --hq-threshold ${params.hq_completeness} \\
        --mq-threshold ${params.mq_completeness} \\
        --output-json ${meta.id}.genome_qc.json \\
        --output-report ${meta.id}.genome_qc.txt

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

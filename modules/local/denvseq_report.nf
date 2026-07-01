process DENVSEQ_REPORT {
    label 'process_single'
    publishDir "${params.outdir}/denvseq_report", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2.1 conda-forge::jinja2=3.1.3'

    input:
    path qc_csv
    path multiqc_report
    path annotation_files

    output:
    path 'DENVseq_Report.html', emit: report
    path 'versions.yml',        emit: versions

    script:
    """
    python3 ${projectDir}/bin/denvseq_report.py \\
        --qc-csv ${qc_csv} \\
        --annotation-dir . \\
        --output DENVseq_Report.html \\
        --version "1.0.0" \\
        --institution "${params.institution}"

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

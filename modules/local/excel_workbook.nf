process EXCEL_WORKBOOK {
    label 'process_single'
    publishDir "${params.outdir}/excel", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2.1 conda-forge::xlsxwriter=3.2.0 conda-forge::openpyxl=3.1.2'

    input:
    path qc_csv
    path serotype_jsons
    path genome_qc_jsons
    path clade_tsvs

    output:
    path 'DENVseq_Results.xlsx', emit: xlsx
    path 'versions.yml',         emit: versions

    script:
    """
    # Extract sample list from qc_csv
    SAMPLES=\$(python3 -c "
import pandas as pd
df = pd.read_csv('${qc_csv}')
print(' '.join(df['sample_id'].tolist()))
")

    python3 ${projectDir}/bin/generate_excel.py \\
        --results-dir \$(pwd) \\
        --samples \$SAMPLES \\
        --output DENVseq_Results.xlsx \\
        --pipeline-version "1.0.0"

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
        xlsxwriter: \$( python3 -c "import xlsxwriter; print(xlsxwriter.__version__)" )
    VERSIONS
    """
}

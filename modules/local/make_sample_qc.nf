process MAKE_SAMPLE_QC {
    label 'process_single'
    publishDir "${params.outdir}", mode: params.publish_dir_mode,
        pattern: "overall.qc.csv"

    conda 'conda-forge::python=3.11 conda-forge::pandas=2.2.1'

    input:
    path all_jsons
    path serotype_jsons

    output:
    path 'overall.qc.csv',      emit: csv
    path 'overall.qc.json',     emit: json
    path 'versions.yml',        emit: versions

    script:
    """
    # Extract sample list from JSON files
    SAMPLES=\$(python3 -c "
import glob, json, os
samples = []
for f in glob.glob('*_validation.json'):
    try:
        d = json.load(open(f))
        s = d.get('sample_id') or os.path.basename(f).replace('_validation.json','')
        samples.append(s)
    except: pass
print(' '.join(sorted(samples)))
")

    python3 ${projectDir}/bin/make_sample_qc.py \\
        --results-dir . \\
        --samples \$SAMPLES \\
        --output-csv overall.qc.csv \\
        --output-json overall.qc.json

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
        pandas: \$( python3 -c "import pandas; print(pandas.__version__)" )
    VERSIONS
    """
}

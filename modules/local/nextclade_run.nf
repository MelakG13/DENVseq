process NEXTCLADE_RUN {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/nextclade", mode: params.publish_dir_mode

    conda 'bioconda::nextclade=3.14.0'
    container 'quay.io/biocontainers/nextclade:3.14.0--h9ee0642_0'

    input:
    tuple val(meta), path(fasta), path(serotype_json)
    path  nextclade_db

    output:
    tuple val(meta), path('*.nextclade.tsv'),  emit: tsv
    tuple val(meta), path('*.nextclade.json'), emit: json
    path 'versions.yml',                       emit: versions

    script:
    """
    SEROTYPE=\$(python3 -c "import json; d=json.load(open('${serotype_json}')); print(d.get('serotype','DENV2'))")
    DATASET_DIR="${nextclade_db}/\${SEROTYPE}"

    if [ ! -f "\${DATASET_DIR}/reference.fasta" ]; then
        echo "Downloading Nextclade dataset for \${SEROTYPE}..."
        mkdir -p \${DATASET_DIR}
        # Nextclade v3.14.0 dataset names: nextstrain/dengue/denv{1-4}
        DSET_NAME="nextstrain/dengue/\$(echo \${SEROTYPE} | tr '[:upper:]' '[:lower:]')"
        nextclade dataset get \\
            --name "\${DSET_NAME}" \\
            --output-dir \${DATASET_DIR} \\
            2>&1 || echo "Dataset download failed; using fallback"
    fi

    nextclade run \\
        --input-dataset \${DATASET_DIR} \\
        --output-tsv  ${meta.id}.nextclade.tsv \\
        --output-json ${meta.id}.nextclade.json \\
        --jobs ${task.cpus} \\
        ${fasta} \\
        2>&1

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        nextclade: \$( nextclade --version 2>&1 | sed 's/nextclade //' )
    VERSIONS
    """
}

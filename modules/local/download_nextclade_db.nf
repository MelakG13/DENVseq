process DOWNLOAD_NEXTCLADE_DB {
    label 'process_single'
    storeDir "${projectDir}/databases/nextclade"

    conda 'bioconda::nextclade=3.14.0'
    container 'quay.io/biocontainers/nextclade:3.14.0--h9ee0642_0'

    output:
    path ".", emit: db

    script:
    """
    for ST in denv1 denv2 denv3 denv4; do
        DSET="nextstrain/dengue/\${ST}"
        OUTDIR="\$(echo \${ST} | tr '[:lower:]' '[:upper:]')"
        mkdir -p \${OUTDIR}
        nextclade dataset get --name "\${DSET}" --output-dir \${OUTDIR} 2>&1 \\
            || echo "WARNING: \${DSET} download failed"
    done
    """
}

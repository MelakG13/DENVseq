process DOWNLOAD_KRAKEN2_DB {
    label 'process_high'
    storeDir "${projectDir}/databases/kraken2"

    conda 'bioconda::kraken2=2.1.3'

    output:
    path "viral", emit: db

    when:
    !params.kraken2_db

    script:
    """
    mkdir -p viral
    kraken2-build --download-taxonomy --db viral 2>&1
    kraken2-build --download-library viral --db viral 2>&1
    kraken2-build --build --db viral --threads ${task.cpus} 2>&1
    """
}

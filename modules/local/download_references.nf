process DOWNLOAD_REFERENCES {
    label 'process_single'
    storeDir "${projectDir}/references"

    conda 'conda-forge::curl=8.7.1 bioconda::bwa-mem2=2.2.1 bioconda::samtools=1.21'

    output:
    path "DENV*.fasta",            emit: references
    path "reference_metadata.json", emit: metadata

    script:
    """
    python3 ${projectDir}/bin/download_references.py \\
        --output-dir . \\
        --metadata reference_metadata.json
    """
}

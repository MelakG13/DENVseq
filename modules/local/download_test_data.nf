/*
================================================================================
    MODULE: DOWNLOAD_TEST_DATA
    Convenience process so the test data can be (re)generated as part of a
    Nextflow run, e.g.:
        nextflow run . -entry PREPARE_TEST_DATA -profile docker
    Most users will just run bin/download_test_data.py directly (see
    test_data/README.md) — this module exists for CI automation.
================================================================================
*/

process DOWNLOAD_TEST_DATA {
    label 'process_low'
    publishDir "${projectDir}/test_data", mode: 'copy'
    tag "all_serotypes"

    conda 'conda-forge::python=3.11 conda-forge::curl=8.7.1 bioconda::sra-tools=3.1.1 bioconda::seqtk=1.4 conda-forge::pigz=2.8'

    output:
    path 'samplesheet_illumina.csv', emit: samplesheet
    path 'fastqs/*.fastq.gz',        emit: fastqs
    path 'test_data_provenance.json', emit: provenance
    path 'README.md',                emit: readme

    script:
    def subsample = params.test_data_subsample ?: 200000
    """
    python3 ${projectDir}/bin/download_test_data.py \\
        --outdir . \\
        --subsample ${subsample}
    """
}

workflow PREPARE_TEST_DATA {
    DOWNLOAD_TEST_DATA()
}

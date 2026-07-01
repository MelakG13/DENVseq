process DOWNLOAD_HOSTILE_INDEX {
    label 'process_single'
    storeDir "${params.hostile_cache}"

    conda 'bioconda::hostile=2.0.2 bioconda::bowtie2=2.5.4'
    container 'quay.io/biocontainers/hostile:2.0.2--pyhdfd78af_0'

    output:
    path "${params.hostile_index}", emit: index

    script:
    """
    export HOSTILE_CACHE_DIR=\$(pwd)
    hostile index fetch --name ${params.hostile_index} --bowtie2 2>&1
    """
}

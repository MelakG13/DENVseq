process FASTQC {
    tag "${meta.id}_${suffix}"
    label 'process_medium'
    publishDir "${params.outdir}/fastqc/${suffix}", mode: params.publish_dir_mode

    conda 'bioconda::fastqc=0.12.1'
    container 'quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0'

    input:
    tuple val(meta), path(reads)
    val   suffix

    output:
    tuple val(meta), path('*.zip'),  emit: zip
    tuple val(meta), path('*.html'), emit: html
    path 'versions.yml',             emit: versions

    script:
    """
    fastqc --threads ${task.cpus} --outdir . ${reads}

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        fastqc: \$( fastqc --version | sed 's/FastQC v//' )
    VERSIONS
    """
}

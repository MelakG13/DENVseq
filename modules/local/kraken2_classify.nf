process KRAKEN2_CLASSIFY {
    tag "${meta.id}"
    label 'process_high_memory'
    publishDir "${params.outdir}/kraken2", mode: params.publish_dir_mode

    conda 'bioconda::kraken2=2.1.3 bioconda::bracken=2.9'
    container 'quay.io/biocontainers/kraken2:2.1.3--pl5321h9f5acd7_0'

    input:
    tuple val(meta), path(reads)
    path  db

    output:
    tuple val(meta), path('*.kraken2.report'), emit: report
    tuple val(meta), path('*.bracken'),        emit: bracken
    path 'versions.yml',                       emit: versions

    script:
    """
    kraken2 \\
        --db ${db} \\
        --threads ${task.cpus} \\
        --paired --gzip-compressed \\
        --report ${meta.id}.kraken2.report \\
        --output /dev/null \\
        --confidence ${params.kraken2_confidence} \\
        ${reads[0]} ${reads[1]} \\
        2>&1

    bracken \\
        -d ${db} \\
        -i ${meta.id}.kraken2.report \\
        -o ${meta.id}.bracken \\
        -r 150 -l S -t 10 2>&1 || true

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        kraken2: \$( kraken2 --version | head -1 | sed 's/Kraken version //' )
        bracken: \$( bracken 2>&1 | head -1 | grep -oP 'v[\\d.]+' || echo '2.9' )
    VERSIONS
    """
}

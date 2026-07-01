process MOSDEPTH {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/mosdepth", mode: params.publish_dir_mode

    conda 'bioconda::mosdepth=0.3.9'
    container 'quay.io/biocontainers/mosdepth:0.3.9--hd299d5a_0'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path('*.per-base.bed.gz'),      emit: per_base
    tuple val(meta), path('*.mosdepth.summary.txt'), emit: summary
    tuple val(meta), path('*.global.dist.txt'),       emit: dist
    path 'versions.yml',                              emit: versions

    script:
    """
    mosdepth \\
        --threads ${task.cpus} \\
        --no-abbrev \\
        --quantize 0:1:10:20:100: \\
        ${meta.id} \\
        ${bam}

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        mosdepth: \$( mosdepth --version 2>&1 | sed 's/mosdepth //' )
    VERSIONS
    """
}

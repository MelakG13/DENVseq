process VALIDATE_INPUT {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/validation", mode: params.publish_dir_mode,
        pattern: "*.json"

    conda 'conda-forge::python=3.11'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path(reads),          emit: reads
    tuple val(meta), path('*.json'),        emit: json
    path 'versions.yml',                   emit: versions

    script:
    """
    python3 ${projectDir}/bin/validate_input.py \\
        --r1 ${reads[0]} \\
        --r2 ${reads[1]} \\
        --sample ${meta.id} \\
        --output ${meta.id}_validation.json

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

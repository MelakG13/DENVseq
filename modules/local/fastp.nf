process FASTP {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/fastp", mode: params.publish_dir_mode,
        pattern: "*.{json,html}"

    conda 'bioconda::fastp=0.23.4'
    container 'quay.io/biocontainers/fastp:0.23.4--h5f740d0_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*_trimmed_R{1,2}.fastq.gz'), emit: reads
    tuple val(meta), path('*.json'),                     emit: json
    tuple val(meta), path('*.html'),                     emit: html
    path 'versions.yml',                                 emit: versions

    script:
    """
    fastp \\
        --in1 ${reads[0]} --in2 ${reads[1]} \\
        --out1 ${meta.id}_trimmed_R1.fastq.gz \\
        --out2 ${meta.id}_trimmed_R2.fastq.gz \\
        --json ${meta.id}_fastp.json \\
        --html ${meta.id}_fastp.html \\
        --thread ${task.cpus} \\
        --detect_adapter_for_pe \\
        --trim_poly_g --poly_g_min_len 10 \\
        --trim_poly_x --poly_x_min_len 10 \\
        --cut_right --cut_right_window_size 4 \\
        --cut_right_mean_quality ${params.quality_cutoff} \\
        --length_required ${params.min_read_length} \\
        --low_complexity_filter --complexity_threshold 30 \\
        --correction --overlap_len_require 30 \\
        2>&1

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        fastp: \$( fastp --version 2>&1 | sed -e 's/fastp //' )
    VERSIONS
    """
}

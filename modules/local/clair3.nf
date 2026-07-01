process CLAIR3 {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/clair3", mode: params.publish_dir_mode

    conda 'bioconda::clair3=1.0.9'
    container 'hkubal/clair3:latest'

    input:
    tuple val(meta), path(bam), path(bai), path(reference)

    output:
    tuple val(meta), path('*.vcf.gz'), path(reference), emit: vcf
    path 'versions.yml',                               emit: versions

    script:
    def model    = params.local_model ?: params.model ?: 'r941_min_hac_g507'
    def model_dir = params.local_model ? "--model_path ${params.local_model}" : "--model_path /opt/models/${model}"
    """
    run_clair3.sh \\
        --bam_fn=${bam} \\
        --ref_fn=${reference} \\
        --threads=${task.cpus} \\
        --platform=ont \\
        ${model_dir} \\
        --output=. \\
        --include_all_ctgs \\
        2>&1

    mv merge_output.vcf.gz ${meta.id}_clair3.vcf.gz 2>/dev/null || true

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        clair3: \$( run_clair3.sh --version 2>&1 | grep -oP 'v[\\d.]+' | head -1 || echo 'latest' )
    VERSIONS
    """
}

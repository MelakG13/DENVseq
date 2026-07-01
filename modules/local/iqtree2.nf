process IQTREE2 {
    tag "all_samples"
    label 'process_high'
    publishDir "${params.outdir}/phylogeny", mode: params.publish_dir_mode

    conda 'bioconda::iqtree=2.3.6'
    container 'quay.io/biocontainers/iqtree:2.3.6--h21ec9f0_0'

    input:
    path alignment

    output:
    path '*.treefile',  emit: treefile
    path '*.iqtree',    emit: log
    path '*.model.gz',  emit: model
    path 'versions.yml', emit: versions

    script:
    """
    iqtree2 \\
        -s ${alignment} \\
        -m MFP \\
        -B ${params.bootstrap} \\
        -T ${task.cpus} \\
        --prefix all_samples \\
        -alrt 1000 \\
        --redo \\
        2>&1

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        iqtree2: \$( iqtree2 --version 2>&1 | grep -oP 'IQ-TREE [\\d.]+' | sed 's/IQ-TREE //' )
    VERSIONS
    """
}

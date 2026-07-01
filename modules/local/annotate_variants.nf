process ANNOTATE_VARIANTS {
    tag "${meta.id}"
    label 'process_single'
    publishDir "${params.outdir}/annotation", mode: params.publish_dir_mode

    conda 'conda-forge::python=3.11 conda-forge::biopython=1.83 conda-forge::pandas=2.2.1'

    input:
    tuple val(meta), path(variants_vcf), path(consensus_fasta), path(serotype_json)

    output:
    tuple val(meta), path('*_annotation.tsv'), emit: tsv
    tuple val(meta), path('*.gff3'),           emit: gff
    tuple val(meta), path('*.html'),           emit: html
    path 'versions.yml',                       emit: versions

    script:
    """
    python3 ${projectDir}/bin/annotate_variants.py \\
        --vcf ${variants_vcf} \\
        --consensus ${consensus_fasta} \\
        --serotype-json ${serotype_json} \\
        --refs-dir ${projectDir}/references \\
        --sample ${meta.id} \\
        --output-tsv ${meta.id}_annotation.tsv \\
        --output-gff ${meta.id}_features.gff3 \\
        --output-report ${meta.id}_annotation.html

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        python: \$( python3 --version | sed 's/Python //' )
    VERSIONS
    """
}

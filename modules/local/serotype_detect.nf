process SEROTYPE_DETECT {
    tag "${meta.id}"
    label 'process_medium'
    publishDir "${params.outdir}/serotyping", mode: params.publish_dir_mode

    conda 'bioconda::mash=2.3 bioconda::bwa-mem2=2.2.1 bioconda::samtools=1.21 bioconda::blast=2.16.0 bioconda::seqtk=1.4 conda-forge::python=3.11 conda-forge::biopython=1.83'

    input:
    tuple val(meta), path(reads)
    path  references

    output:
    tuple val(meta), path('*.serotype.json'),  emit: json
    tuple val(meta), path('*.serotype.txt'),   emit: report
    path 'versions.yml',                       emit: versions

    script:
    """
    python3 ${projectDir}/bin/determine_serotype.py \\
        --r1 ${reads[0]} \\
        --r2 ${reads[1]} \\
        --refs-dir . \\
        --sample ${meta.id} \\
        --threads ${task.cpus} \\
        --output-json ${meta.id}.serotype.json \\
        --output-report ${meta.id}.serotype.txt

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        mash: \$( mash --version )
        bwa-mem2: \$( bwa-mem2 version )
        blast: \$( blastn -version | head -1 | grep -oP '[\\d.]+' | head -1 )
    VERSIONS
    """
}

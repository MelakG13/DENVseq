process BWAMEM2_MEM {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/bwamem2", mode: params.publish_dir_mode,
        pattern: "*.{flagstat,idxstats}"

    conda 'bioconda::bwa-mem2=2.2.1 bioconda::samtools=1.21'
    container 'quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_0'

    input:
    tuple val(meta), path(reads), path(reference)

    output:
    tuple val(meta), path('*.bam'), path(reference), emit: bam
    tuple val(meta), path('*.flagstat'),              emit: flagstat
    tuple val(meta), path('*.idxstats'),              emit: idxstats
    path 'versions.yml',                              emit: versions

    script:
    def rg = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA\\tLB:${meta.id}_lib1"
    """
    # Index reference if needed
    [ -f "${reference}.bwt.2bit.64" ] || bwa-mem2 index ${reference}

    bwa-mem2 mem \\
        -t ${task.cpus} \\
        -R '${rg}' \\
        -M \\
        ${reference} ${reads[0]} ${reads[1]} 2>bwamem2.log \\
        | samtools view -bS -q ${params.min_mapq} -F 4 \\
        | samtools sort -@ ${task.cpus} -o ${meta.id}.bam

    samtools flagstat ${meta.id}.bam > ${meta.id}.flagstat
    samtools idxstats ${meta.id}.bam > ${meta.id}.idxstats

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        bwa-mem2: \$( bwa-mem2 version )
        samtools: \$( samtools --version | head -1 | sed 's/samtools //' )
    VERSIONS
    """
}

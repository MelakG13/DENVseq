process HOSTILE_CLEAN {
    tag "${meta.id}"
    label 'process_high'
    publishDir "${params.outdir}/hostile", mode: params.publish_dir_mode,
        pattern: "*.json"

    conda 'bioconda::hostile=2.0.2 bioconda::bowtie2=2.5.4'
    container 'quay.io/biocontainers/hostile:2.0.2--pyhdfd78af_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('*_clean_R{1,2}.fastq.gz'), emit: reads
    tuple val(meta), path('*.json'),                   emit: json
    path 'versions.yml',                               emit: versions

    script:
    def index = params.hostile_index ?: 'human-t2t-hla.rs-viral-202401_ml-phage-202401'
    def cache = params.hostile_cache ?: 'databases/hostile'
    """
    export HOSTILE_CACHE_DIR=${cache}
    mkdir -p ${cache}

    # Hostile v2: Bowtie2 auto-selected for paired reads (--aligner auto)
    # DO NOT pass --aligner minimap2 for paired Illumina data
    hostile clean \\
        --fastq1 ${reads[0]} \\
        --fastq2 ${reads[1]} \\
        --index ${index} \\
        --output . \\
        --threads ${task.cpus} \\
        --force \\
        2>hostile.log | tee ${meta.id}_hostile_raw.json

    # Hostile v2 output: <stem>.clean_1.fastq.gz / .clean_2.fastq.gz
    R1_STEM=\$(basename ${reads[0]} .fastq.gz)
    R2_STEM=\$(basename ${reads[1]} .fastq.gz)
    mv "\${R1_STEM}.clean_1.fastq.gz" ${meta.id}_clean_R1.fastq.gz
    mv "\${R2_STEM}.clean_2.fastq.gz" ${meta.id}_clean_R2.fastq.gz

    # Enrich JSON with sample ID
    python3 -c "
import json, sys
with open('${meta.id}_hostile_raw.json') as f: d = json.load(f)
d = d[0] if isinstance(d, list) else d
d['sample_id'] = '${meta.id}'
ri = d.get('reads_in', 0)
ro = d.get('reads_out', 0)
d['host_pct']     = round((ri-ro)/ri*100, 4) if ri > 0 else 0.0
d['retained_pct'] = round(ro/ri*100, 4) if ri > 0 else 100.0
with open('${meta.id}_hostile_stats.json','w') as f: json.dump(d, f, indent=2)
"

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        hostile: \$( hostile --version 2>&1 | sed 's/hostile //' )
        bowtie2: \$( bowtie2 --version | head -1 | sed 's/.*bowtie2.*//' | grep -oP '[\\.0-9]+' | head -1 )
    VERSIONS
    """
}

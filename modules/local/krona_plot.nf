process KRONA_PLOT {
    tag "${meta.id}"
    label 'process_low'
    publishDir "${params.outdir}/krona", mode: params.publish_dir_mode

    conda 'bioconda::krona=2.8.1'
    container 'quay.io/biocontainers/krona:2.8.1--pl5321hdfd78af_1'

    input:
    tuple val(meta), path(report)

    output:
    tuple val(meta), path('*.krona.html'), emit: html
    path 'versions.yml',                   emit: versions

    script:
    """
    # Convert Kraken2 report to Krona input
    python3 -c "
with open('${report}') as f:
    lines = f.readlines()
with open('krona_input.txt','w') as out:
    for line in lines:
        p = line.strip().split('\t')
        if len(p) >= 6:
            count = int(p[1])
            name  = p[5].strip()
            if count > 0:
                out.write(f'{count}\t{name}\n')
"
    ktImportText krona_input.txt -o ${meta.id}.krona.html

    cat <<-VERSIONS > versions.yml
    "${task.process}":
        krona: \$( ktImportText 2>&1 | head -2 | grep -oP 'KronaTools [\\d.]+' | sed 's/KronaTools //' )
    VERSIONS
    """
}

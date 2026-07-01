/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: PIPELINE_INITIALISATION / PIPELINE_COMPLETION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

workflow PIPELINE_INITIALISATION {

    take:
    version
    validate_params
    monochrome_logs
    nextflow_cli_args
    outdir
    input

    main:

    if (params.version) {
        log.info "DENVseq v${workflow.manifest.version}"
        System.exit(0)
    }

    if (params.help) {
        log.info """
        ╔══════════════════════════════════════════════════════════════════╗
        ║  DENVseq v1.0.0 — Dengue Virus WGS Analysis                    ║
        ║  Melak Getu                      ║
        ╚══════════════════════════════════════════════════════════════════╝

        Usage:
          nextflow run ephi-bioinformatics/denvseq \\
              -profile <docker|singularity|conda> \\
              --platform <illumina|nanopore> \\
              --input <SAMPLESHEET_CSV> \\
              --outdir <OUTDIR>

        ── Mandatory ────────────────────────────────────────────────────────
          --input        Path to comma-separated samplesheet CSV
          --outdir       Output directory
          --platform     illumina | nanopore

        ── Reference ────────────────────────────────────────────────────────
          --reference    Custom reference FASTA (skip auto serotype detection)
          --amplicon     Amplicon mode (requires --primer_bed)
          --primer_bed   Primer BED file

        ── Thresholds ───────────────────────────────────────────────────────
          --min_read_length     [75]
          --quality_cutoff      [30]
          --min_depth           [10]
          --min_allele_freq     [0.03]
          --consensus_min_depth [10]

        ── Skips ────────────────────────────────────────────────────────────
          --skip_hostile
          --skip_taxonomy
          --skip_nextclade
          --skip_phylogeny
          --skip_annotation
          --skip_markduplicates

        ── Nanopore only ─────────────────────────────────────────────────────
          --model        Clair3 model name (required for nanopore)
          --local_model  Path to local Clair3 model directory

        ── Profiles ──────────────────────────────────────────────────────────
          conda           mamba           docker          singularity
          test_illumina   test_nanopore   slurm

        ── Examples ─────────────────────────────────────────────────────────
          # Illumina
          nextflow run ephi-bioinformatics/denvseq \\
              -profile docker --platform illumina \\
              --input samplesheet.csv --outdir results -resume

          # Nanopore
          nextflow run ephi-bioinformatics/denvseq \\
              -profile singularity --platform nanopore \\
              --input samplesheet.csv --model r941_min_hac_g507 \\
              --outdir results

          # Test Illumina
          nextflow run ephi-bioinformatics/denvseq \\
              -profile test_illumina,docker

        """.stripIndent()
        System.exit(0)
    }

    // Validate nanopore model requirement
    if (params.platform == 'nanopore' && !params.model && !params.local_model) {
        log.error "ERROR: --model <CLAIR3_MODEL> is required for nanopore data."
        log.error "       Run: nextflow run ephi-bioinformatics/denvseq --help"
        System.exit(1)
    }

    log.info """
    ╔══════════════════════════════════════════════════════════════════╗
    ║   DENVseq v${workflow.manifest.version} — Dengue Virus WGS     ║
    ║   Melak Getu                     ║
    ╚══════════════════════════════════════════════════════════════════╝
      Input        : ${params.input}
      Platform     : ${params.platform}
      Output       : ${params.outdir}
      Profile      : ${workflow.profile}
      Min depth    : ${params.min_depth}x
      Min AF       : ${params.min_allele_freq}
      Bootstrap    : ${params.bootstrap}
      Skip hostile : ${params.skip_hostile}
      Skip phylo   : ${params.skip_phylogeny}
      Resume       : ${workflow.resume}
    """.stripIndent()

    // Parse samplesheet
    Channel
        .fromPath(params.input, checkIfExists: true)
        .splitCsv(header: true, sep: ',', strip: true)
        .map { row ->
            if (!row.sample) {
                error "Samplesheet is missing 'sample' column: ${row}"
            }
            if (!row.fastq_1) {
                error "Samplesheet is missing 'fastq_1' column for sample: ${row.sample}"
            }

            def meta = [ id: row.sample ]

            def reads = row.fastq_2 && row.fastq_2.trim() != ''
                ? [ file(row.fastq_1, checkIfExists: true),
                    file(row.fastq_2, checkIfExists: true) ]
                : [ file(row.fastq_1, checkIfExists: true) ]

            meta.single_end = reads.size() == 1

            [ meta, reads ]
        }
        .set { ch_samplesheet }

    emit:
    samplesheet = ch_samplesheet
    versions    = Channel.empty()
}

workflow PIPELINE_COMPLETION {

    take:
    outdir
    monochrome_logs

    main:

    workflow.onComplete {
        def ok  = workflow.success
        def msg = ok ? 'COMPLETED SUCCESSFULLY' : 'FAILED'

        log.info """
${ok ? '\033[0;32m' : '\033[0;31m'}
╔══════════════════════════════════════════════════════════════════╗
║  DENVseq Pipeline ${msg}
║  Duration   : ${workflow.duration}
╠══════════════════════════════════════════════════════════════════╣
║  Results    : ${outdir}
║  Report     : ${outdir}/denvseq_report/DENVseq_Report.html
║  MultiQC    : ${outdir}/multiqc/DENVseq_multiqc_report.html
║  Excel      : ${outdir}/excel/DENVseq_Results.xlsx
║  QC table   : ${outdir}/overall.qc.csv
╚══════════════════════════════════════════════════════════════════╝
\033[0m
        """.stripIndent()
    }

    workflow.onError {
        log.error "Pipeline error: ${workflow.errorMessage}"
    }
}

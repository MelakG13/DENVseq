/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    DENVseq workflow
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Main DENV WGS analysis workflow.
    Supports both Illumina and Nanopore platforms.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES AND SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// Setup
include { DOWNLOAD_REFERENCES       } from '../modules/local/download_references'
include { DOWNLOAD_HOSTILE_INDEX    } from '../modules/local/download_hostile_index'
include { DOWNLOAD_KRAKEN2_DB       } from '../modules/local/download_kraken2_db'
include { DOWNLOAD_NEXTCLADE_DB     } from '../modules/local/download_nextclade_db'

// QC
include { VALIDATE_INPUT            } from '../modules/local/validate_input'
include { FASTQC                    } from '../modules/local/fastqc'
include { FASTP                     } from '../modules/local/fastp'

// Host depletion
include { HOSTILE_CLEAN             } from '../modules/local/hostile_clean'

// Taxonomy
include { KRAKEN2_CLASSIFY          } from '../modules/local/kraken2_classify'
include { KRONA_PLOT                } from '../modules/local/krona_plot'

// Serotyping
include { SEROTYPE_DETECT           } from '../modules/local/serotype_detect'

// Illumina consensus workflow
include { ILLUMINA_CONSENSUS        } from '../subworkflows/local/illumina_consensus'

// Nanopore consensus workflow
include { NANOPORE_CONSENSUS        } from '../subworkflows/local/nanopore_consensus'

// Post-consensus
include { GENOME_QC                 } from '../modules/local/genome_qc'
include { NEXTCLADE_RUN             } from '../modules/local/nextclade_run'

// Phylogeny
include { COLLECT_SEQUENCES         } from '../modules/local/collect_sequences'
include { FETCH_GLOBAL_CONTEXT      } from '../modules/local/fetch_global_context'
include { MAFFT                     } from '../modules/local/mafft'
include { IQTREE2                   } from '../modules/local/iqtree2'
include { VISUALIZE_TREE            } from '../modules/local/visualize_tree'

// Annotation
include { ANNOTATE_VARIANTS         } from '../modules/local/annotate_variants'

// Reporting
include { COVERAGE_PLOT             } from '../modules/local/coverage_plot'
include { MULTIQC                   } from '../modules/local/multiqc'
include { MAKE_SAMPLE_QC            } from '../modules/local/make_sample_qc'
include { DENVSEQ_REPORT            } from '../modules/local/denvseq_report'
include { EXCEL_WORKBOOK            } from '../modules/local/excel_workbook'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow DENVseq {

    take:
    samplesheet // channel: [ val(meta), path(fastq_1), path(fastq_2) ]

    main:

    ch_versions      = Channel.empty()
    ch_multiqc_files = Channel.empty()

    // ──────────────────────────────────────────────────────────────────────────
    // SETUP: Download references and databases if missing
    // ──────────────────────────────────────────────────────────────────────────
    DOWNLOAD_REFERENCES ()
    ch_refs = DOWNLOAD_REFERENCES.out.references

    if ( !params.skip_hostile ) {
        DOWNLOAD_HOSTILE_INDEX ()
    }

    if ( !params.skip_taxonomy ) {
        DOWNLOAD_KRAKEN2_DB ()
        ch_kraken2_db = DOWNLOAD_KRAKEN2_DB.out.db
    }

    if ( !params.skip_nextclade ) {
        DOWNLOAD_NEXTCLADE_DB ()
        ch_nextclade_db = DOWNLOAD_NEXTCLADE_DB.out.db
    }

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 1: Input Validation
    // ──────────────────────────────────────────────────────────────────────────
    VALIDATE_INPUT ( samplesheet )
    ch_validated     = VALIDATE_INPUT.out.reads
    ch_valid_json    = VALIDATE_INPUT.out.json
    ch_versions      = ch_versions.mix( VALIDATE_INPUT.out.versions )

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 2: Raw Read QC (FastQC)
    // ──────────────────────────────────────────────────────────────────────────
    FASTQC ( ch_validated, 'raw' )
    ch_multiqc_files = ch_multiqc_files.mix( FASTQC.out.zip.collect{it[1]} )
    ch_versions      = ch_versions.mix( FASTQC.out.versions.first() )

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 3: Read Trimming (fastp)
    // Rationale: fastp is chosen over Trimmomatic and BBDuk.
    //   - Auto adapter detection (no FASTA file needed)
    //   - PolyG/X trimming critical for NovaSeq/VSP2 2-colour chemistry
    //   - 3–4x faster than Trimmomatic; JSON output for MultiQC
    // ──────────────────────────────────────────────────────────────────────────
    FASTP ( ch_validated )
    ch_trimmed       = FASTP.out.reads
    ch_multiqc_files = ch_multiqc_files.mix( FASTP.out.json.collect{it[1]} )
    ch_versions      = ch_versions.mix( FASTP.out.versions.first() )

    // Post-trim QC
    FASTQC ( ch_trimmed, 'trimmed' )
    ch_multiqc_files = ch_multiqc_files.mix( FASTQC.out.zip.collect{it[1]} )

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 4: Host Depletion (Hostile v2.0.2)
    // Rationale: Hostile chosen over Kraken2 filtering and Bowtie2 subtraction.
    //   - T2T-CHM13 + HLA + viral/phage masked index
    //   - Bowtie2 auto-selected for paired Illumina reads (v2 default)
    //   - Index: human-t2t-hla.rs-viral-202401_ml-phage-202401
    //     prevents false removal of DENV reads (0.037% masked)
    // ──────────────────────────────────────────────────────────────────────────
    ch_dehosted = ch_trimmed
    if ( !params.skip_hostile ) {
        HOSTILE_CLEAN ( ch_trimmed )
        ch_dehosted      = HOSTILE_CLEAN.out.reads
        ch_multiqc_files = ch_multiqc_files.mix( HOSTILE_CLEAN.out.json.collect{it[1]} )
        ch_versions      = ch_versions.mix( HOSTILE_CLEAN.out.versions.first() )
    }

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 5: Taxonomic Classification (Kraken2 + Bracken + Krona)
    // Rationale: Kraken2 chosen over Centrifuge and Kaiju.
    //   - Fastest k-mer classifier; >95% sensitivity for DENV
    //   - Viral database; Bracken for species-level abundance
    //   - Krona for interactive visualisation
    // ──────────────────────────────────────────────────────────────────────────
    ch_kraken_report = Channel.empty()
    if ( !params.skip_taxonomy ) {
        KRAKEN2_CLASSIFY ( ch_dehosted, ch_kraken2_db )
        ch_kraken_report = KRAKEN2_CLASSIFY.out.report
        ch_multiqc_files = ch_multiqc_files.mix( ch_kraken_report.collect{it[1]} )
        ch_versions      = ch_versions.mix( KRAKEN2_CLASSIFY.out.versions.first() )

        KRONA_PLOT ( ch_kraken_report )
    }

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 6: Serotype Detection (Mash + BWA-MEM2)
    // Rationale: Two-stage approach.
    //   Stage 1 — Mash MinHash on reads: identifies serotype in seconds,
    //             works even at very low coverage.
    //   Stage 2 — BWA-MEM2 subsample mapping: quantitative confirmation
    //             with mapped %, mean depth, breadth per serotype.
    //   Mixed infection flagged if secondary serotype >30% of top score.
    // ──────────────────────────────────────────────────────────────────────────
    SEROTYPE_DETECT ( ch_dehosted, ch_refs.collect() )
    ch_serotype  = SEROTYPE_DETECT.out.json
    ch_versions  = ch_versions.mix( SEROTYPE_DETECT.out.versions.first() )

    // Join reads with serotype-assigned reference
    ch_reads_with_ref = ch_dehosted
        .join( ch_serotype )
        .map { meta, reads, serotype_json ->
            def serotype = new groovy.json.JsonSlurper()
                .parseText( serotype_json.text ).serotype ?: 'DENV2'
            def ref = file( "${projectDir}/references/${serotype}.fasta" )
            [ meta + [ serotype: serotype ], reads, ref ]
        }

    // ──────────────────────────────────────────────────────────────────────────
    // STEPS 7–10: Platform-specific consensus workflow
    // ──────────────────────────────────────────────────────────────────────────
    ch_consensus    = Channel.empty()
    ch_variants     = Channel.empty()
    ch_bam          = Channel.empty()
    ch_depth        = Channel.empty()
    ch_cov_stats    = Channel.empty()
    ch_mapping_stats = Channel.empty()

    if ( params.platform == 'illumina' ) {
        //
        // Illumina subworkflow:
        //   BWA-MEM2 → Picard MarkDuplicates → mosdepth
        //   → iVar variants → iVar consensus
        //
        ILLUMINA_CONSENSUS ( ch_reads_with_ref )
        ch_consensus     = ILLUMINA_CONSENSUS.out.consensus
        ch_variants      = ILLUMINA_CONSENSUS.out.variants
        ch_bam           = ILLUMINA_CONSENSUS.out.bam
        ch_depth         = ILLUMINA_CONSENSUS.out.depth
        ch_cov_stats     = ILLUMINA_CONSENSUS.out.cov_stats
        ch_mapping_stats = ILLUMINA_CONSENSUS.out.mapping_stats
        ch_multiqc_files = ch_multiqc_files.mix(
            ILLUMINA_CONSENSUS.out.flagstat.collect{it[1]},
            ILLUMINA_CONSENSUS.out.markdup_metrics.collect{it[1]}
        )
        ch_versions = ch_versions.mix( ILLUMINA_CONSENSUS.out.versions )

    } else if ( params.platform == 'nanopore' ) {
        //
        // Nanopore subworkflow:
        //   NanoQ → Minimap2 → Clair3 → VCF filter
        //   → depth mask → bcftools consensus
        //
        NANOPORE_CONSENSUS ( ch_reads_with_ref )
        ch_consensus     = NANOPORE_CONSENSUS.out.consensus
        ch_variants      = NANOPORE_CONSENSUS.out.variants
        ch_bam           = NANOPORE_CONSENSUS.out.bam
        ch_depth         = NANOPORE_CONSENSUS.out.depth
        ch_cov_stats     = NANOPORE_CONSENSUS.out.cov_stats
        ch_mapping_stats = NANOPORE_CONSENSUS.out.mapping_stats
        ch_versions      = ch_versions.mix( NANOPORE_CONSENSUS.out.versions )
    }

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 11: Genome Quality Assessment
    // Categories: HIGH_QUALITY / MEDIUM_QUALITY / LOW_QUALITY / FAILED
    // ──────────────────────────────────────────────────────────────────────────
    GENOME_QC (
        ch_consensus
            .join( ch_cov_stats )
    )
    ch_genome_qc = GENOME_QC.out.json
    ch_versions  = ch_versions.mix( GENOME_QC.out.versions.first() )

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 12: Genotype / Clade Assignment (Nextclade v3.14.0)
    // Rationale: Nextclade chosen over Genome Detective and BLAST phylogeny.
    //   - WHO-endorsed DENV1-4 curated datasets
    //   - Deterministic clade nomenclature (reproducible surveillance)
    //   - Simultaneously reports QC, AA changes, frame shifts
    //   - Falls back to BLAST if datasets unavailable
    // ──────────────────────────────────────────────────────────────────────────
    ch_clade = Channel.empty()
    if ( !params.skip_nextclade ) {
        NEXTCLADE_RUN (
            ch_consensus.join( ch_serotype ),
            ch_nextclade_db
        )
        ch_clade    = NEXTCLADE_RUN.out.tsv
        ch_versions = ch_versions.mix( NEXTCLADE_RUN.out.versions.first() )
    }

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 15: Variant Annotation
    // ──────────────────────────────────────────────────────────────────────────
    ch_annotation = Channel.empty()
    if ( !params.skip_annotation ) {
        ANNOTATE_VARIANTS (
            ch_variants.join( ch_consensus ).join( ch_serotype )
        )
        ch_annotation = ANNOTATE_VARIANTS.out.tsv
        ch_versions   = ch_versions.mix( ANNOTATE_VARIANTS.out.versions.first() )
    }

    // ──────────────────────────────────────────────────────────────────────────
    // Coverage plots (Step 18)
    // ──────────────────────────────────────────────────────────────────────────
    COVERAGE_PLOT (
        ch_depth.join( ch_serotype ).join( ch_variants )
    )

    // ──────────────────────────────────────────────────────────────────────────
    // STEPS 13–14: MSA + Phylogeny (MAFFT + IQ-TREE2)
    // Rationale:
    //   MAFFT: best accuracy for 30-35% divergent DENV sequences; --auto
    //   IQ-TREE2: ModelFinder auto-selection + UFBoot2 (1000); gold standard
    // ──────────────────────────────────────────────────────────────────────────
    if ( !params.skip_phylogeny ) {
        COLLECT_SEQUENCES (
            ch_consensus.collect{ it[1] },
            ch_genome_qc.collect{ it[1] },
            ch_refs.collect()
        )

        FETCH_GLOBAL_CONTEXT (
            COLLECT_SEQUENCES.out.manifest
        )

        MAFFT (
            COLLECT_SEQUENCES.out.fasta
                .combine( FETCH_GLOBAL_CONTEXT.out.fasta )
        )

        IQTREE2 ( MAFFT.out.aln )

        VISUALIZE_TREE (
            IQTREE2.out.treefile,
            COLLECT_SEQUENCES.out.manifest,
            ch_clade.collect{ it[1] }.ifEmpty([])
        )
    }

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 16: MultiQC
    // ──────────────────────────────────────────────────────────────────────────
    MULTIQC (
        ch_multiqc_files.collect()
    )
    ch_versions = ch_versions.mix( MULTIQC.out.versions )

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 11b: Per-sample QC table (overall.qc.csv equivalent)
    // ──────────────────────────────────────────────────────────────────────────
    MAKE_SAMPLE_QC (
        ch_valid_json.collect{ it[1] }
            .combine( FASTP.out.json.collect{ it[1] } )
            .combine( ch_mapping_stats.collect{ it[1] } )
            .combine( ch_cov_stats.collect{ it[1] } )
            .combine( ch_genome_qc.collect{ it[1] } )
            .combine( ch_clade.ifEmpty([Channel.empty()]).collect{ it[1] }.ifEmpty([[]])),
        ch_serotype.collect{ it[1] }
    )

    // ──────────────────────────────────────────────────────────────────────────
    // STEP 16–17: Final HTML report + Excel workbook
    // ──────────────────────────────────────────────────────────────────────────
    DENVSEQ_REPORT (
        MAKE_SAMPLE_QC.out.csv,
        MULTIQC.out.report,
        ch_annotation.ifEmpty([]).collect{ it[1] }.ifEmpty([[]])
    )

    EXCEL_WORKBOOK (
        MAKE_SAMPLE_QC.out.csv,
        ch_serotype.collect{ it[1] },
        ch_genome_qc.collect{ it[1] },
        ch_clade.ifEmpty([]).collect{ it[1] }.ifEmpty([[]])
    )

    emit:
    multiqc_report = MULTIQC.out.report
    versions       = ch_versions
}

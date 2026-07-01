/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: ILLUMINA_CONSENSUS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Steps 7–10 for Illumina data:
      7. Reference genome (auto-selected per detected serotype)
      8. BWA-MEM2 mapping → Picard MarkDuplicates → mosdepth coverage
      9. iVar variant calling
     10. iVar consensus generation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

include { BWAMEM2_MEM           } from '../../modules/local/bwamem2_mem'
include { SAMTOOLS_SORT_INDEX    } from '../../modules/local/samtools_sort_index'
include { PICARD_MARKDUP         } from '../../modules/local/picard_markdup'
include { MOSDEPTH               } from '../../modules/local/mosdepth'
include { IVAR_VARIANTS          } from '../../modules/local/ivar_variants'
include { IVAR_CONSENSUS         } from '../../modules/local/ivar_consensus'

workflow ILLUMINA_CONSENSUS {

    take:
    reads_with_ref // channel: [ val(meta), path(reads), path(reference) ]

    main:

    ch_versions = Channel.empty()

    // ── Step 8: Map to serotype-matched reference ──────────────────────────
    // BWA-MEM2: chosen over Minimap2 and Bowtie2
    //   - AVX512 SIMD; 2.3x faster than BWA-MEM with identical output
    //   - Best sensitivity for 150bp reads against 10.7kb DENV genome
    //   - Minimap2 has lower sensitivity for paired-end short reads
    //   - Bowtie2 has lower sensitivity for multi-mismatch reads (DENV evolution)
    BWAMEM2_MEM ( reads_with_ref )
    ch_versions = ch_versions.mix( BWAMEM2_MEM.out.versions.first() )

    SAMTOOLS_SORT_INDEX ( BWAMEM2_MEM.out.bam )
    ch_versions = ch_versions.mix( SAMTOOLS_SORT_INDEX.out.versions.first() )

    // ── Duplicate marking ─────────────────────────────────────────────────
    ch_bam_for_dedup = SAMTOOLS_SORT_INDEX.out.bam
    ch_markdup_metrics = Channel.empty()
    if ( !params.skip_markduplicates ) {
        PICARD_MARKDUP ( SAMTOOLS_SORT_INDEX.out.bam )
        ch_bam_for_dedup   = PICARD_MARKDUP.out.bam
        ch_markdup_metrics = PICARD_MARKDUP.out.metrics
        ch_versions        = ch_versions.mix( PICARD_MARKDUP.out.versions.first() )
    }

    // ── Coverage analysis ─────────────────────────────────────────────────
    // mosdepth: chosen as fastest per-base depth tool
    //   - 10x faster than samtools depth for large files
    //   - Quantised coverage bins (0:1:10:20:100:) in one pass
    MOSDEPTH ( ch_bam_for_dedup )
    ch_versions = ch_versions.mix( MOSDEPTH.out.versions.first() )

    // ── Step 9: Variant calling ───────────────────────────────────────────
    // iVar v1.4.3: chosen over LoFreq and FreeBayes
    //   - Purpose-built for viral WGS and amplicon sequencing
    //   - Min allele freq 3% (intrahost variant detection)
    //   - Used by WHO/CDC for all Flavivirus surveillance
    IVAR_VARIANTS ( ch_bam_for_dedup )
    ch_versions = ch_versions.mix( IVAR_VARIANTS.out.versions.first() )

    // ── Step 10: Consensus generation ────────────────────────────────────
    // N-masking below min_depth threshold (default 10x)
    IVAR_CONSENSUS ( ch_bam_for_dedup )
    ch_versions = ch_versions.mix( IVAR_CONSENSUS.out.versions.first() )

    emit:
    consensus      = IVAR_CONSENSUS.out.fasta          // [ meta, fasta ]
    variants       = IVAR_VARIANTS.out.vcf             // [ meta, vcf ]
    bam            = ch_bam_for_dedup                  // [ meta, bam, bai, ref ]
    depth          = MOSDEPTH.out.per_base             // [ meta, bed.gz ]
    cov_stats      = MOSDEPTH.out.summary              // [ meta, txt ]
    mapping_stats  = BWAMEM2_MEM.out.flagstat          // [ meta, txt ]
    flagstat       = BWAMEM2_MEM.out.flagstat          // [ meta, txt ]
    markdup_metrics = ch_markdup_metrics               // [ meta, txt ]
    versions       = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW: NANOPORE_CONSENSUS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Steps 7–10 for Nanopore data:
      7. Reference (serotype-matched)
      8. NanoQ QC → Minimap2 mapping → mosdepth coverage
      9. Clair3 variant calling → VCF filtering / masking
     10. bcftools consensus generation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

nextflow.enable.dsl = 2

include { NANOQ              } from '../../modules/local/nanoq'
include { MINIMAP2_ALIGN     } from '../../modules/local/minimap2_align'
include { SAMTOOLS_SORT_INDEX } from '../../modules/local/samtools_sort_index'
include { MOSDEPTH           } from '../../modules/local/mosdepth'
include { CLAIR3             } from '../../modules/local/clair3'
include { VCF_FILTER_MASK    } from '../../modules/local/vcf_filter_mask'
include { DEPTH_MASK         } from '../../modules/local/depth_mask'
include { BCFTOOLS_NORM      } from '../../modules/local/bcftools_norm'
include { BCFTOOLS_CONSENSUS } from '../../modules/local/bcftools_consensus'

workflow NANOPORE_CONSENSUS {

    take:
    reads_with_ref // channel: [ val(meta), path(reads), path(reference) ]

    main:

    ch_versions = Channel.empty()

    // ── Read QC ───────────────────────────────────────────────────────────
    // NanoQ: fast Rust-based length/quality filter for ONT reads
    ch_reads = reads_with_ref.map { meta, reads, ref -> [ meta, reads ] }
    ch_ref   = reads_with_ref.map { meta, reads, ref -> [ meta, ref   ] }

    NANOQ ( ch_reads )
    ch_filtered = NANOQ.out.reads
    ch_versions = ch_versions.mix( NANOQ.out.versions.first() )

    // ── Mapping (Minimap2) ────────────────────────────────────────────────
    // Minimap2 is the correct choice for ONT long reads (map-ont preset)
    // BWA-MEM2 is used for Illumina; Minimap2 for Nanopore
    MINIMAP2_ALIGN (
        ch_filtered.join( ch_ref )
    )
    ch_versions = ch_versions.mix( MINIMAP2_ALIGN.out.versions.first() )

    SAMTOOLS_SORT_INDEX ( MINIMAP2_ALIGN.out.bam )
    ch_bam      = SAMTOOLS_SORT_INDEX.out.bam
    ch_versions = ch_versions.mix( SAMTOOLS_SORT_INDEX.out.versions.first() )

    // ── Coverage ──────────────────────────────────────────────────────────
    MOSDEPTH ( ch_bam )
    ch_versions = ch_versions.mix( MOSDEPTH.out.versions.first() )

    // ── Variant calling (Clair3) ──────────────────────────────────────────
    // Clair3: deep learning-based ONT variant caller
    // Requires a flowcell-specific model
    CLAIR3 (
        ch_bam.join( ch_ref )
    )
    ch_versions = ch_versions.mix( CLAIR3.out.versions.first() )

    // ── VCF filtering and masking mixed sites ─────────────────────────────
    // Sites with 2 < QUAL < 7 OR 30% < AF < 60% → masked with N
    VCF_FILTER_MASK ( CLAIR3.out.vcf )
    ch_versions = ch_versions.mix( VCF_FILTER_MASK.out.versions.first() )

    // ── Depth mask ────────────────────────────────────────────────────────
    DEPTH_MASK (
        ch_bam.join( ch_ref )
    )
    ch_versions = ch_versions.mix( DEPTH_MASK.out.versions.first() )

    // ── Normalise VCF ────────────────────────────────────────────────────
    BCFTOOLS_NORM (
        VCF_FILTER_MASK.out.vcf.join( ch_ref )
    )
    ch_versions = ch_versions.mix( BCFTOOLS_NORM.out.versions.first() )

    // ── Consensus generation ──────────────────────────────────────────────
    BCFTOOLS_CONSENSUS (
        BCFTOOLS_NORM.out.vcf
            .join( DEPTH_MASK.out.bed )
            .join( ch_ref )
    )
    ch_versions = ch_versions.mix( BCFTOOLS_CONSENSUS.out.versions.first() )

    emit:
    consensus      = BCFTOOLS_CONSENSUS.out.fasta      // [ meta, fasta ]
    variants       = VCF_FILTER_MASK.out.vcf           // [ meta, vcf ]
    bam            = ch_bam                            // [ meta, bam, bai, ref ]
    depth          = MOSDEPTH.out.per_base             // [ meta, bed.gz ]
    cov_stats      = MOSDEPTH.out.summary              // [ meta, txt ]
    mapping_stats  = MINIMAP2_ALIGN.out.flagstat       // [ meta, txt ]
    versions       = ch_versions
}

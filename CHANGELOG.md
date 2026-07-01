# DENVseq Changelog

## [1.0.0] - 2025-06-01

### Initial release

Full production-grade Dengue virus WGS analysis pipeline.

**Platform support**
- Illumina paired-end (VSP2 and other)
- Nanopore (Clair3-based)

**Steps implemented**
- Input validation (gzip integrity, pairing, read counts)
- FastQC raw + post-trim QC
- fastp trimming (polyG/X, adapter auto-detect)
- Hostile v2.0.2 host depletion (viral+phage-masked index)
- Kraken2 + Bracken + Krona taxonomic classification
- Mash + BWA-MEM2 two-stage serotype detection (DENV1-4)
- Automatic NCBI RefSeq reference download
- BWA-MEM2 mapping (Illumina) / Minimap2 (Nanopore)
- Picard MarkDuplicates
- mosdepth coverage analysis
- iVar variant calling + consensus (Illumina)
- Clair3 + VCF filter + bcftools consensus (Nanopore)
- Genome quality assessment (HQ/MQ/LQ/FAILED)
- Nextclade v3.14.0 clade assignment (DENV1-4 datasets)
- MAFFT + IQ-TREE2 phylogenetics with global context sequences
- Variant annotation (AA changes, known mutations)
- MultiQC aggregated QC report
- Per-sample overall.qc.csv
- DENVseq_Report.html (per-sample and run summary)
- 17-sheet Excel workbook with conditional formatting

**Tools (verified June 2025)**
- FastQC 0.12.1, fastp 0.23.4, MultiQC 1.27
- Hostile 2.0.2 + Bowtie2 2.5.4
- Kraken2 2.1.3, Bracken 2.9, Krona 2.8.1
- BWA-MEM2 2.2.1, SAMtools 1.21, Picard 3.3.0
- mosdepth 0.3.9
- iVar 1.4.3, BCFtools 1.21
- Mash 2.3, BLAST 2.16.0
- Nextclade 3.14.0
- MAFFT 7.526, IQ-TREE2 2.3.6
- SPAdes 4.0.0 (serotyping helper)
- Minimap2 2.28, Clair3 (latest)

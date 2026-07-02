# DENVseq: Dengue Virus WGS Analysis Pipeline

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A524.10.0-brightgreen.svg)](https://www.nextflow.io/)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

---

## Table of Contents
- [Introduction](#introduction)
- [Installation](#installation)
- [Resource Requirements](#resource-requirements)
- [Usage](#usage)
  - [Illumina](#illumina)
  - [Nanopore](#nanopore)
  - [Serotype Reference Assignment](#serotype-reference-assignment)
  - [Amplicon and Primer Files](#amplicon-and-primer-files)
  - [Dengue classification and clustering](#dengue-classification-and-clustering)
  - [More Run Options](#more-run-options)
  - [Testing](#testing)
- [Outputs](#outputs)
- [Steps](#steps)
  - [Illumina Steps](#illumina-steps)
  - [Nanopore Steps](#nanopore-steps)
- [Troubleshooting](#troubleshooting)
- [Credits](#credits)
- [Citations](#citations)

---

## Introduction

**DENVseq** is a Dengue virus (DENV) whole-genome sequencing analysis pipeline
for both Illumina and Nanopore platforms. It implements a reference-based read
mapping approach that automatically detects DENV serotype (DENV-1 through DENV-4),
assigns the correct reference genome, and produces:

- Whole-genome consensus sequences (FASTA)
- Per-sample variant calls (VCF + annotated TSV)
- WHO-aligned genotype/clade assignments (Nextclade)
- Maximum-likelihood phylogenetic trees (IQ-TREE2)
- Interactive HTML reports with coverage plots and QC tables
- A 17-sheet Excel workbook with traffic-light formatting
- MultiQC aggregated QC report

DENVseq follows the [nf-core](https://nf-co.re/) workflow conventions and is
organized around the analysis steps commonly used in dengue genomic surveillance
studies: serotype confirmation, whole-genome consensus generation, genotype or
clade assignment, and phylogenetic placement.

```mermaid
flowchart TD
    A[Raw reads] --> B[Quality control and adapter trimming]
    B --> C[Host depletion]
    C --> D[Serotype detection and reference selection]
    D --> E[Read mapping and consensus generation]
    E --> F[Variant calling and low-confidence masking]
    F --> G[Annotation and QC reporting]
    G --> H[Nextclade genotype/clade assignment]
    H --> I[MAFFT + IQ-TREE2 phylogeny]
    I --> J[HTML / Excel / MultiQC outputs]
```

---

## Installation

> **Note:** If you are new to Nextflow and nf-core, please refer to
> [this page](https://nf-co.re/docs/usage/installation) on how to set up Nextflow.
> Test your setup with `-profile test_illumina` before running on real data.

Installation requires Nextflow ≥ 24.10.0 and a dependency manager.

### Step 1 — Install Nextflow

```bash
# With conda (recommended)
conda create -n nextflow -c conda-forge -c bioconda nextflow
conda activate nextflow
```

### Step 2 — Choose a dependency manager

| Profile | Command | Notes |
|---------|---------|-------|
| `conda` | `-profile conda` | Requires conda/mamba installed |
| `mamba` | `-profile mamba` | Faster conda solver |
| `docker` | `-profile docker` | Requires Docker daemon |
| `singularity` | `-profile singularity` | Best for HPC/SLURM |

### Step 3 — Generate test data and validate your setup

The repository does **not** ship pre-downloaded FASTQ files (real sequencing
data is too large for git and SRA accessions can become unavailable over
time). Instead, generate fresh test data — one real public sample per DENV
serotype — with a single command:

```bash
# Downloads one Illumina paired-end WGS sample per serotype (DENV1–4)
# from public NCBI SRA / ENA records, subsampled to ~200k read pairs each,
# and writes a ready-to-use samplesheet automatically.
bash test_data/generate_test_data.sh

# Or call the Python script directly with more control:
python3 bin/download_test_data.py \
    --outdir test_data \
    --subsample 200000
```

Requires `sra-tools`, `seqtk`, `pigz`, and `curl`:
```bash
conda install -c bioconda -c conda-forge sra-tools seqtk pigz curl
```

This produces:
```
test_data/
├── samplesheet_illumina.csv        ← ready for -profile test_illumina
├── test_data_provenance.json       ← exact SRA/ENA accessions used
├── README.md                       ← auto-generated, lists sources
└── fastqs/
    ├── DENV1_test_R1.fastq.gz
    ├── DENV1_test_R2.fastq.gz
    ├── DENV2_test_R1.fastq.gz  ...  (one pair per serotype)
```

**How serotype data is sourced** (in order of preference):
1. Live search of NCBI SRA for paired-end Illumina DENV-*N* runs
2. Live search of the ENA Portal API (independent fallback if NCBI is
   rate-limited/unreachable)
3. User-supplied accessions via `--accessions-file` (see
   [`test_data/my_verified_accessions.tsv.template`](test_data/my_verified_accessions.tsv.template)
   if you want to pin specific runs you've personally verified)
4. **Synthetic fallback**: if no real public run can be found or
   downloaded (e.g. no internet access), reads are simulated directly from
   the real NCBI RefSeq genome for that serotype (NC_001477.1, NC_001474.2,
   NC_001475.2, NC_002640.1). This guarantees `-profile test_illumina`
   always works for smoke-testing pipeline mechanics, even fully offline —
   `test_data/README.md` and the run log clearly flag any sample that used
   synthetic data so it's never mistaken for real validation.

Then run the test profile:

```bash
nextflow run MelakG13/DENVseq \
    -profile test_illumina,conda \
    --outdir test_results
```

---

## Resource Requirements

By default, the BWA-MEM2 step allocates **12 CPUs and 72 GB RAM** using the
`process_high` label. This can be adjusted with a custom config file:

```bash
nextflow run MelakG13/DENVseq \
    -profile conda \
    --input samplesheet.csv \
    --outdir results \
    -c my_resources.config
```

**Minimum tested:** 2 CPUs, 8 GB RAM (with throttled BWA-MEM2)
**Recommended:** 16 CPUs, 64 GB RAM
**Dell Precision 7865 Tower:** Fully supported for ≤100 samples

---

## Usage

### Illumina

Prepare a samplesheet CSV:

**samplesheet.csv**
```csv
sample,fastq_1,fastq_2
DENV_Sample01,/path/to/sample01_R1.fastq.gz,/path/to/sample01_R2.fastq.gz
DENV_Sample02,/path/to/sample02_R1.fastq.gz,/path/to/sample02_R2.fastq.gz
DENV_Sample03,/path/to/sample03_R1.fastq.gz,/path/to/sample03_R2.fastq.gz
```

Each row = one sample with its paired Illumina FASTQ files.

Run the pipeline:

```bash
nextflow run MelakG13/DENVseq \
    -profile conda \
    --input samplesheet.csv \
    --outdir results \
    --platform illumina
```

### Nanopore

**samplesheet.csv**
```csv
sample,fastq_1,fastq_2
DENV_ONT_01,/path/to/sample01.fastq.gz,
DENV_ONT_02,/path/to/sample02.fastq.gz,
```

Each row = one sample with its single-end Nanopore FASTQ.

```bash
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv \
    --outdir results \
    --platform nanopore \
    --model r941_min_hac_g507 \
    -profile conda
```

#### Clair3 Models

The Nanopore pipeline uses Clair3 for variant calling. You must specify
a model matching your flowcell, pore, speed, and basecalling model:

```bash
# Common models
--model r941_min_hac_g507       # R9.4.1, MinION, high accuracy
--model r1041_e82_400bps_hac_g632  # R10.4.1, 400 bps, high accuracy
--model r1041_e82_400bps_sup_g615  # R10.4.1, 400 bps, super accuracy
```

Use a local model directory:
```bash
--local_model /path/to/my_clair3_model/
```

#### Variant Quality Filtering (Nanopore)

Sites are masked with N if:
- QUAL < `--min_variant_qual_c3` (default: 7)
- Allele frequency between 30%–60% (mixed/uncertain sites)

Adjust thresholds:
```bash
--min_variant_qual_c3 5     # Lower quality threshold
--min_mask_freq_c3 0.2      # Mask sites with AF > 20% non-consensus
```

---

### Serotype Reference Assignment

DENVseq automatically detects DENV serotype per sample using a two-stage approach:

**Stage 1 — Mash MinHash screen:**  
Fast k-mer comparison against all 4 DENV RefSeq references. Identifies serotype
in seconds even at low coverage.

**Stage 2 — BWA-MEM2 confirmation mapping:**  
Sub-samples 100K read pairs and maps to each reference. Assigns based on highest
mapped %, mean depth, and genome breadth.

Mixed infections (secondary serotype >30% of top score) are flagged automatically.

**Reference genomes used (auto-downloaded from NCBI RefSeq):**

| Serotype | Accession | Strain |
|----------|-----------|--------|
| DENV-1 | NC_001477.1 | Hawaii |
| DENV-2 | NC_001474.2 | Thailand/16681/84 |
| DENV-3 | NC_001475.2 | H87 |
| DENV-4 | NC_002640.1 | 814669 |

**Override with a single custom reference:**
```bash
--reference /path/to/my_denv_reference.fasta
```

---

### Amplicon and Primer Files

Both Illumina and Nanopore support amplicon data. Provide a BED file:

```bash
--amplicon --primer_bed /path/to/primers.bed
```

**primer.bed format:**
```
<CHROM>       <START> <END>   <PRIMER_NAME>       <POOL> <DIR>
NC_001474.2   1       25      DENV2_1_LEFT        1      +
NC_001474.2   400     425     DENV2_2_LEFT        2      +
NC_001474.2   500     525     DENV2_1_RIGHT       1      -
NC_001474.2   900     925     DENV2_2_RIGHT       2      -
```

Supported direction suffixes: `_LEFT/_RIGHT`, `_L/_R`, `_FORWARD/_REVERSE`, `_F/_R`

---

### Dengue classification and clustering

Dengue virus does not currently have a universally adopted identifier system
comparable to the high-resolution sequence-based labels used for some other
pathogens. For that reason, DENVseq reports the classification schemes that are
widely used in dengue genomics and surveillance:

- Serotype: DENV-1 to DENV-4
- Genotype and/or clade assignment from Nextclade
- Phylogenetic cluster or lineage inferred from the analysis outputs
- Closest reference genome and pairwise SNP distance when relevant

This approach is consistent with published dengue sequencing studies, where the
primary goals are to confirm the infecting serotype, place samples in a
phylogenetic context, and identify locally circulating lineages. If a project
needs a local cluster label, it can use a study-specific naming convention such
as `DENV2-COS-000001`, but that should be documented as a local identifier
rather than an official dengue classification.

---

### More Run Options

```bash
# Resume after interruption
nextflow run MelakG13/DENVseq \
    -profile conda \
    --input samplesheet.csv \
    --outdir results \
    -resume

# Skip host depletion (e.g. reads already dehosted)
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv \
    --outdir results \
    --skip_hostile

# Skip phylogenetics (faster for large cohorts)
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv \
    --outdir results \
    --skip_phylogeny

# Custom resource limits
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv \
    --outdir results \
    --max_cpus 8 \
    --max_memory 32.GB

# Use params file instead of CLI flags
nextflow run MelakG13/DENVseq \
    -params-file my_params.json \
    -profile singularity

# Print pipeline DAG
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv \
    -preview \
    -with-dag pipeline_dag.html

# Dry run (validate inputs, no execution)
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv \
    --outdir results \
    -stub
```

**Example `my_params.json`:**
```json
{
    "input":           "samplesheet.csv",
    "outdir":          "results",
    "platform":        "illumina",
    "min_depth":       10,
    "min_allele_freq": 0.03,
    "bootstrap":       1000,
    "skip_phylogeny":  false,
    "institution":     "Ethiopian Public Health Institute",
    "max_cpus":        16,
    "max_memory":      "64.GB"
}
```

> **Warning:** Always use `-params-file` or CLI flags for pipeline parameters.
> Never put params in custom `-c` config files; see
> [Nextflow docs](https://www.nextflow.io/docs/latest/config.html).

---

### Testing

```bash
# Illumina test
nextflow run MelakG13/DENVseq \
    -profile test_illumina,conda

# Nanopore test
nextflow run MelakG13/DENVseq \
    -profile test_nanopore,conda

# Generate synthetic test data first
bash test_data/generate_test_data.sh
```

---

## Outputs

| File | Location | Description |
|------|----------|-------------|
| `DENVseq_Report.html` | `results/reports/` | Main interactive HTML report |
| `overall.qc.csv` | `results/` | Per-sample QC summary table |
| `DENVseq_Results.xlsx` | `results/excel/` | 17-sheet Excel workbook |
| `DENVseq_multiqc_report.html` | `results/multiqc/` | Aggregated QC (MultiQC) |
| `<sample>_consensus.fasta` | `results/consensus/` | Whole-genome consensus |
| `<sample>_variants.tsv` | `results/variants/` | iVar variant table |
| `<sample>_variants.vcf` | `results/variants/` | VCF format variants |
| `<sample>.nextclade.tsv` | `results/nextclade/` | Clade/genotype assignments |
| `all_samples.treefile` | `results/phylogeny/` | Newick phylogenetic tree |
| `all_samples_tree.pdf` | `results/phylogeny/` | Publication-ready tree PDF |
| `all_samples_tree_interactive.html` | `results/phylogeny/` | Interactive Plotly tree |
| `<sample>_coverage_plot.pdf` | `results/coverage/` | Per-sample coverage plot |
| `<sample>.krona.html` | `results/krona/` | Interactive taxonomy plot |

---

## Steps

### Illumina Steps

1. **Input Validation** — gzip integrity, read pairing, file size, MD5
2. **FastQC** (raw reads) — per-base quality, adapter content, GC, duplication
3. **fastp** — adapter removal, polyG/X trimming, quality filtering, low-complexity
4. **FastQC** (trimmed reads) — post-trim QC verification
5. **Hostile v2.0.2** — human host read removal (viral+phage-masked T2T-CHM13 index;
   Bowtie2 auto-selected for paired reads; prevents false DENV read removal)
6. **Kraken2 + Bracken** — taxonomic classification; Krona interactive plots
7. **Serotype Detection** — Mash MinHash screen + BWA-MEM2 mapping confirmation;
   mixed infection flagging
8. **Reference Download** — auto-downloads DENV1-4 RefSeq genomes if absent
9. **BWA-MEM2** — map to serotype-matched reference (MAPQ ≥ 20)
10. **Picard MarkDuplicates** — PCR/optical duplicate flagging
11. **mosdepth** — per-base depth + quantised coverage bins (1x/10x/20x/100x)
12. **iVar variants** — variant calling (AF ≥ 3%, depth ≥ 10x)
13. **iVar consensus** — consensus generation; N-masking below min depth
14. **Genome QC** — completeness, N%, coverage; assigns HQ/MQ/LQ/FAILED category
15. **Nextclade v3.14.0** — WHO genotype/clade assignment for DENV1-4
16. **Collect sequences** — filter by quality, combine with references
17. **Fetch global context** — download representative global DENV sequences
18. **MAFFT** — multiple sequence alignment (--auto mode)
19. **IQ-TREE2** — ML phylogeny (ModelFinder + UFBoot2 1000)
20. **Tree visualisation** — PDF + interactive HTML phylogenetic tree
21. **Variant annotation** — amino acid effects, known mutations (E, NS1, NS3, NS5)
22. **Coverage plots** — per-sample depth plots with gene track annotations
23. **MultiQC** — aggregate all QC metrics into one report
24. **Sample QC table** — overall.qc.csv per-sample summary
25. **DENVseq Report** — full HTML + PDF pipeline report
26. **Excel workbook** — 17-sheet Excel with traffic-light conditional formatting

### Nanopore Steps

1. **Input Validation**
2. **FastQC** (raw reads)
3. **NanoQ** — ONT-specific length/quality filtering
4. **Hostile v2.0.2** — host read removal (minimap2 for single-end Nanopore)
5. **Kraken2 + Bracken** — taxonomic classification
6. **Serotype Detection** — Mash + Minimap2 mapping confirmation
7. **Reference Download**
8. **Minimap2** — long-read mapping (map-ont preset)
9. **mosdepth** — coverage analysis
10. **Clair3** — deep learning ONT variant calling
11. **VCF filter / mask** — quality + AF-based site masking
12. **Depth mask** — low-coverage region masking BED
13. **bcftools norm** — VCF normalisation
14. **bcftools consensus** — consensus generation with N-masking
15. **Genome QC** (same as Illumina)
16. **Nextclade v3.14.0** (same as Illumina)
17–25. Same as Illumina steps 16–24

---

## Troubleshooting

**Resume after failure:**
```bash
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv --outdir results -resume
```

**Rerun a specific step:**
```bash
nextflow run MelakG13/DENVseq \
    --input samplesheet.csv --outdir results \
    -resume \
    -process.IVAR_VARIANTS.maxRetries 3
```

**Hostile index download fails:**
```bash
export HOSTILE_CACHE_DIR=databases/hostile
hostile index fetch \
    --name human-t2t-hla.rs-viral-202401_ml-phage-202401 \
    --bowtie2
```

**Nextclade dataset unavailable:**
```bash
nextclade dataset get \
    --name nextstrain/dengue/denv2 \
    --output-dir databases/nextclade/DENV2
```

**Memory error (BWA-MEM2):**  
Add to a custom config file and pass with `-c`:
```groovy
process {
    withName: 'BWAMEM2_MEM' {
        cpus   = 8
        memory = { 32.GB * task.attempt }
    }
}
```

**Check logs:**
```bash
ls results/pipeline_info/
cat .nextflow.log | grep -E "ERROR|WARN"
```

---

## Credits

DENVseq was developed by the Melak Getu.

The pipeline structure follows the [nf-core](https://nf-co.re/) framework and
is tailored to dengue virus whole-genome sequencing and genomic surveillance
workflows, including serotype detection, consensus generation, genotype and
clade assignment, and phylogenetic analysis.

**Contact:**
- GitHub: https://github.com/MelakG13

---

## Citations

If you use DENVseq, please cite the tools it uses:

| Tool | Citation |
|------|----------|
| FastQC 0.12.1 | Andrews S. (2010) FastQC |
| fastp 0.23.4 | Chen et al. (2018) Bioinformatics |
| **Hostile 2.0.2** | **Constantinides et al. (2023) Bioinformatics btad728** |
| Bowtie2 2.5.4 | Langmead & Salzberg (2012) Nature Methods |
| Kraken2 2.1.3 | Wood et al. (2019) Genome Biology |
| Bracken 2.9 | Lu et al. (2017) PeerJ Computer Science |
| Krona 2.8.1 | Ondov et al. (2011) BMC Bioinformatics |
| BWA-MEM2 2.2.1 | Vasimuddin et al. (2019) IPDPS |
| SAMtools 1.21 | Danecek et al. (2021) GigaScience |
| Picard 3.3.0 | Broad Institute (2024) |
| iVar 1.4.3 | Grubaugh et al. (2019) Genome Biology |
| mosdepth 0.3.9 | Pedersen & Quinlan (2018) Bioinformatics |
| Mash 2.3 | Ondov et al. (2016) Genome Biology |
| BLAST 2.16.0 | Altschul et al. (1990) J Mol Biol |
| **Nextclade 3.14.0** | **Aksamentov et al. (2021) JOSS** |
| MAFFT 7.526 | Katoh & Standley (2013) Mol Biol Evol |
| **IQ-TREE2 2.3.6** | **Minh et al. (2020) Mol Biol Evol** |
| MultiQC 1.27 | Ewels et al. (2016) Bioinformatics |
| SPAdes 4.0.0 | Bankevich et al. (2012) J Comput Biol |
| Nextflow | Di Tommaso et al. (2017) Nature Biotechnology |
| nf-core | Ewels et al. (2020) Nature Biotechnology |

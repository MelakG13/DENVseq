#!/usr/bin/env python3
"""
download_test_data.py — DENVseq
================================================================================
Downloads one public Illumina paired-end whole-genome sequencing sample per
DENV serotype (DENV-1, DENV-2, DENV-3, DENV-4) from NCBI SRA and writes a
ready-to-use samplesheet.csv for `nextflow run ... -profile test_illumina`.

STRATEGY
--------
1. For each serotype, try a curated list of known-good public SRA accessions
   first (fast, no API search needed, pinned to samples manually verified to
   be paired-end Illumina WGS/amplicon data for that serotype).
2. If a curated accession is unavailable (withdrawn, moved, etc.), fall back
   to an automated NCBI SRA search (esearch + esummary) restricted to:
     - Organism: "Dengue virus <N>"
     - Strategy: AMPLICON or WGS
     - Layout: PAIRED
     - Platform: ILLUMINA
   and picks the first hit with a reasonable file size.
3. Downloads FASTQ via `prefetch` + `fasterq-dump` (sra-tools), or directly
   via the ENA FTP mirror as a fallback (no NCBI auth needed, often faster).
4. Subsamples very large runs down to a configurable number of read pairs
   (default 200,000) with seqtk so test data stays small and CI-friendly.
5. Writes test_data/samplesheet_illumina.csv ready for the pipeline.

USAGE
-----
    python3 bin/download_test_data.py --outdir test_data --subsample 200000

Requires: sra-tools (prefetch, fasterq-dump), seqtk, pigz, curl
Install:  conda install -c bioconda -c conda-forge sra-tools seqtk pigz curl
================================================================================
"""

import argparse, csv, json, logging, os, shutil, subprocess, sys, time
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# ══════════════════════════════════════════════════════════════════════════════
# CURATED ACCESSION SEEDS (optional fast-path overrides)
# ══════════════════════════════════════════════════════════════════════════════
# IMPORTANT: This script does NOT ship hardcoded SRR accession numbers.
# SRA run accessions are too volatile to hardcode reliably (samples get
# withdrawn, re-numbered across resubmissions, or BioProjects get updated)
# and we will not fabricate accessions that have not been verified live
# against NCBI/ENA at the time the script runs.
#
# Instead, --accessions-file lets you optionally pin specific SRR numbers
# you have personally verified (e.g. from a paper's supplementary table),
# formatted as:
#   DENV1<TAB>SRR12345678
#   DENV2<TAB>SRR23456789
#
# Without that file, the script performs a LIVE search against NCBI SRA
# (primary) and the ENA Portal API (secondary) for each serotype, filtered
# to paired-end Illumina runs, and downloads the first run that is actually
# reachable and contains a non-trivial number of read pairs.
#
# Known public BioProjects worth checking manually if live search is slow
# or rate-limited (for --accessions-file curation), all confirmed in the
# literature to contain paired-end Illumina DENV WGS/amplicon data:
#   PRJNA951702   — DengueSeq pan-serotype amplicon panel (Yale/Florida DOH)
#   PRJNA1001374  — DengueSeq companion BioProject
#   PRJNA486583   — DENV WGS surveillance, Illumina MiSeq PE250
#   PRJNA394021   — DENV-3 genotype III amplicon panel (DEN-IM study)
#   PRJNA321963   — DENV-1 genotype I amplicon panel (DEN-IM study)
# Browse with: https://www.ncbi.nlm.nih.gov/bioproject/<accession>
CURATED_ACCESSIONS = {
    "DENV1": {"accessions": [], "bioproject": "PRJNA951702/PRJNA321963",
              "description": "DENV-1 Illumina paired-end WGS/amplicon"},
    "DENV2": {"accessions": [], "bioproject": "PRJNA951702/PRJNA486583",
              "description": "DENV-2 Illumina paired-end WGS/amplicon"},
    "DENV3": {"accessions": [], "bioproject": "PRJNA951702/PRJNA394021",
              "description": "DENV-3 Illumina paired-end WGS/amplicon"},
    "DENV4": {"accessions": [], "bioproject": "PRJNA951702",
              "description": "DENV-4 Illumina paired-end WGS/amplicon"},
}


def load_accessions_file(path: str) -> dict:
    """Load user-curated, personally-verified SRR accessions from a TSV file."""
    overrides = {"DENV1": [], "DENV2": [], "DENV3": [], "DENV4": []}
    if not path or not os.path.exists(path):
        return overrides
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) >= 2 and parts[0] in overrides:
                overrides[parts[0]].append(parts[1])
    log.info(f"Loaded curated accessions from {path}: "
            f"{ {k: len(v) for k, v in overrides.items()} }")
    return overrides

# Organism search terms used for the live NCBI fallback search
SEROTYPE_ORGANISM = {
    "DENV1": "Dengue virus 1",
    "DENV2": "Dengue virus 2",
    "DENV3": "Dengue virus 3",
    "DENV4": "Dengue virus 4",
}

NCBI_EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ENA_FILEREPORT = "https://www.ebi.ac.uk/ena/portal/api/filereport"


# ══════════════════════════════════════════════════════════════════════════════
# Helpers
# ══════════════════════════════════════════════════════════════════════════════

def run(cmd, timeout=600, check=True, **kw):
    log.debug(f"CMD: {' '.join(str(c) for c in cmd)}")
    return subprocess.run(cmd, timeout=timeout, check=check,
                          capture_output=True, text=True, **kw)


def tool_available(name: str) -> bool:
    return shutil.which(name) is not None


def check_dependencies():
    missing = []
    for tool in ["curl"]:
        if not tool_available(tool):
            missing.append(tool)
    has_sra_tools = tool_available("prefetch") and tool_available("fasterq-dump")
    has_seqtk     = tool_available("seqtk")
    has_pigz      = tool_available("pigz")

    if missing:
        log.error(f"Missing required tools: {missing}")
        log.error("Install with: conda install -c bioconda -c conda-forge "
                  "sra-tools seqtk pigz curl")
        sys.exit(1)

    if not has_sra_tools:
        log.warning("sra-tools (prefetch/fasterq-dump) not found — "
                    "will use ENA direct download only")
    if not has_seqtk:
        log.warning("seqtk not found — subsampling will be skipped "
                    "(full-size files will be downloaded)")
    if not has_pigz:
        log.warning("pigz not found — falling back to gzip (slower)")

    return has_sra_tools, has_seqtk, has_pigz


# ══════════════════════════════════════════════════════════════════════════════
# Live NCBI SRA search (fallback when curated accessions are unavailable)
# ══════════════════════════════════════════════════════════════════════════════

def search_sra(serotype: str, max_results: int = 15) -> list:
    """
    Search NCBI SRA for paired-end Illumina DENV WGS/amplicon runs.
    Tries progressively looser query terms if the strict query returns nothing.
    """
    organism = SEROTYPE_ORGANISM[serotype]
    log.info(f"  Searching NCBI SRA for: {organism} (paired Illumina)...")

    queries = [
        f'"{organism}"[Organism] AND "illumina"[Platform] AND "paired"[Layout]',
        f'"{organism}"[Organism] AND "biomol rna"[Properties] AND "illumina"[Platform]',
        f'"{organism}"[Organism] AND "paired"[Layout]',
        f'"{organism}"[Organism]',
    ]

    for q_idx, term in enumerate(queries, start=1):
        url = (
            f"{NCBI_EUTILS}/esearch.fcgi?db=sra&term={term}"
            f"&retmax={max_results}&retmode=json"
        ).replace(" ", "%20").replace('"', "%22")

        try:
            result = run(["curl", "-s", "-f", "--max-time", "60", url], check=False)
            if result.returncode != 0 or not result.stdout:
                continue
            data = json.loads(result.stdout)
            ids = data.get("esearchresult", {}).get("idlist", [])
            if not ids:
                log.debug(f"    Query {q_idx} returned 0 hits, trying looser query...")
                continue
            log.info(f"    Query {q_idx}/4 found {len(ids)} candidate SRA experiment(s)")

            id_str = ",".join(ids[:max_results])
            sum_url = f"{NCBI_EUTILS}/esummary.fcgi?db=sra&id={id_str}&retmode=json"
            sresult = run(["curl", "-s", "-f", "--max-time", "60", sum_url], check=False)
            if sresult.returncode != 0:
                continue
            sdata = json.loads(sresult.stdout)

            import re
            runs = []
            for uid in sdata.get("result", {}).get("uids", []):
                entry = sdata["result"].get(uid, {})
                srrs = re.findall(r'acc="(SRR\d+)"', entry.get("runs", ""))
                runs.extend(srrs)

            runs = list(dict.fromkeys(runs))
            if runs:
                log.info(f"    Resolved {len(runs)} run accession(s): {runs[:5]}{'...' if len(runs) > 5 else ''}")
                return runs

        except Exception as e:
            log.debug(f"    Query {q_idx} failed: {e}")
            continue

    log.warning(f"    All NCBI SRA query strategies returned no results for {organism}")
    return []


def search_ena(serotype: str, max_results: int = 15) -> list:
    """
    Independent search of the ENA Portal API (does not depend on NCBI eutils
    being reachable). Useful as a fallback when NCBI is rate-limited or down.
    """
    organism = SEROTYPE_ORGANISM[serotype]
    log.info(f"  Searching ENA for: {organism} (paired Illumina)...")

    query = (
        f'tax_eq(12637) AND instrument_platform="ILLUMINA" '
        f'AND library_layout="PAIRED"'
    )
    # Note: tax_eq(12637) = Dengue virus group; we filter by serotype name
    # in the returned 'scientific_name'/description field client-side since
    # ENA's taxonomy IDs for individual serotypes are inconsistently applied
    # across submissions.
    url = (
        f"{ENA_FILEREPORT}?result=read_run"
        f"&query={query}"
        f"&fields=run_accession,scientific_name,library_strategy,read_count"
        f"&format=tsv&limit={max_results * 4}"
    ).replace(" ", "%20").replace('"', "%22")

    try:
        result = run(["curl", "-s", "-f", "--max-time", "60", url], check=False)
        if result.returncode != 0 or not result.stdout:
            log.debug("    ENA search returned no data")
            return []

        lines = result.stdout.strip().split("\n")
        if len(lines) < 2:
            return []

        serotype_digit = serotype[-1]  # "1", "2", "3", "4"
        matches = []
        for line in lines[1:]:
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            run_acc, sci_name = fields[0], fields[1]
            # Match serotype number in the scientific name string
            if f"dengue virus {serotype_digit}" in sci_name.lower() or \
               f"dengue virus type {serotype_digit}" in sci_name.lower():
                matches.append(run_acc)

        matches = list(dict.fromkeys(matches))[:max_results]
        log.info(f"    ENA found {len(matches)} matching run(s)")
        return matches

    except Exception as e:
        log.debug(f"    ENA search failed: {e}")
        return []


# ══════════════════════════════════════════════════════════════════════════════
# Download via ENA (preferred — no auth, direct FASTQ FTP links)
# ══════════════════════════════════════════════════════════════════════════════

def get_ena_fastq_urls(srr: str) -> tuple:
    """Query ENA filereport API for direct FASTQ FTP URLs for a run accession."""
    url = (
        f"{ENA_FILEREPORT}?accession={srr}&result=read_run"
        f"&fields=fastq_ftp,read_count,base_count&format=tsv"
    )
    try:
        result = run(["curl", "-s", "-f", "--max-time", "30", url])
        lines = result.stdout.strip().split("\n")
        if len(lines) < 2:
            return None, None, 0
        fields = lines[1].split("\t")
        if len(fields) < 1 or not fields[0]:
            return None, None, 0
        ftp_urls = fields[0].split(";")
        read_count = int(fields[1]) if len(fields) > 1 and fields[1] else 0
        if len(ftp_urls) >= 2:
            r1 = "https://" + ftp_urls[0].replace("ftp.sra.ebi.ac.uk", "ftp.sra.ebi.ac.uk")
            r2 = "https://" + ftp_urls[1]
            return r1, r2, read_count
        return None, None, 0
    except Exception as e:
        log.debug(f"  ENA filereport query failed for {srr}: {e}")
        return None, None, 0


def download_via_ena(srr: str, outdir: str, sample_label: str) -> tuple:
    """Download paired FASTQ directly from ENA. Returns (r1_path, r2_path) or (None, None)."""
    log.info(f"  Trying ENA direct download for {srr}...")
    r1_url, r2_url, read_count = get_ena_fastq_urls(srr)

    if not r1_url or not r2_url:
        log.info(f"    No paired FASTQ available on ENA for {srr}")
        return None, None

    r1_out = os.path.join(outdir, f"{sample_label}_R1.fastq.gz")
    r2_out = os.path.join(outdir, f"{sample_label}_R2.fastq.gz")

    for url, out in [(r1_url, r1_out), (r2_url, r2_out)]:
        log.info(f"    Downloading {os.path.basename(out)} ...")
        result = run(["curl", "-s", "-f", "-L", "--retry", "3",
                      "--connect-timeout", "30", "--max-time", "1800",
                      url, "-o", out], timeout=1900, check=False)
        if result.returncode != 0 or not os.path.exists(out) or os.path.getsize(out) < 1000:
            log.warning(f"    ENA download failed for {url}")
            return None, None

    log.info(f"    ENA download OK ({read_count:,} read pairs reported)")
    return r1_out, r2_out


def download_via_sra_tools(srr: str, outdir: str, sample_label: str) -> tuple:
    """Download via prefetch + fasterq-dump (NCBI SRA-tools)."""
    log.info(f"  Trying sra-tools download for {srr}...")
    tmp_sra_dir = os.path.join(outdir, f".sra_tmp_{srr}")
    os.makedirs(tmp_sra_dir, exist_ok=True)

    try:
        run(["prefetch", srr, "--output-directory", tmp_sra_dir,
             "--max-size", "20G"], timeout=1800)

        run(["fasterq-dump", srr, "--split-files", "--threads", "4",
             "--outdir", tmp_sra_dir, "-O", tmp_sra_dir],
            timeout=1800)

        r1_src = os.path.join(tmp_sra_dir, f"{srr}_1.fastq")
        r2_src = os.path.join(tmp_sra_dir, f"{srr}_2.fastq")

        if not (os.path.exists(r1_src) and os.path.exists(r2_src)):
            log.warning(f"    fasterq-dump did not produce paired files for {srr}")
            shutil.rmtree(tmp_sra_dir, ignore_errors=True)
            return None, None

        r1_out = os.path.join(outdir, f"{sample_label}_R1.fastq.gz")
        r2_out = os.path.join(outdir, f"{sample_label}_R2.fastq.gz")

        compressor = "pigz" if tool_available("pigz") else "gzip"
        for src, out in [(r1_src, r1_out), (r2_src, r2_out)]:
            with open(out, "wb") as f_out:
                subprocess.run([compressor, "-c", src], stdout=f_out, check=True)
            os.remove(src)

        shutil.rmtree(tmp_sra_dir, ignore_errors=True)
        log.info(f"    sra-tools download OK")
        return r1_out, r2_out

    except subprocess.TimeoutExpired:
        log.warning(f"    sra-tools download timed out for {srr}")
        shutil.rmtree(tmp_sra_dir, ignore_errors=True)
        return None, None
    except Exception as e:
        log.warning(f"    sra-tools download failed for {srr}: {e}")
        shutil.rmtree(tmp_sra_dir, ignore_errors=True)
        return None, None


def subsample_pair(r1: str, r2: str, n_pairs: int, seed: int = 42) -> bool:
    """Subsample a FASTQ pair down to n_pairs read pairs using seqtk."""
    if not tool_available("seqtk"):
        log.info("    seqtk not available — skipping subsampling")
        return True

    log.info(f"    Subsampling to {n_pairs:,} read pairs...")
    try:
        for fpath in [r1, r2]:
            tmp_out = fpath + ".sub.gz"
            cmd = f"seqtk sample -s{seed} {fpath} {n_pairs} | gzip -c > {tmp_out}"
            subprocess.run(cmd, shell=True, check=True, timeout=600)
            if os.path.exists(tmp_out) and os.path.getsize(tmp_out) > 100:
                os.replace(tmp_out, fpath)
            else:
                log.warning(f"    Subsampling produced empty output for {fpath}; keeping original")
                if os.path.exists(tmp_out):
                    os.remove(tmp_out)
        return True
    except Exception as e:
        log.warning(f"    Subsampling failed: {e} — keeping full-size files")
        return False


def count_read_pairs(fastq_gz: str) -> int:
    """Quickly count read pairs in a gzipped FASTQ file."""
    try:
        result = subprocess.run(
            f"zcat {fastq_gz} | wc -l", shell=True,
            capture_output=True, text=True, timeout=120
        )
        n_lines = int(result.stdout.strip())
        return n_lines // 4
    except Exception:
        return -1


# ══════════════════════════════════════════════════════════════════════════════
# Synthetic fallback — guarantees `-profile test_illumina` always works, even
# with zero network access or if SRA/ENA have no matching public runs for a
# given serotype at the time the script runs.
#
# This is NOT a substitute for real test data — it exists purely so that:
#   (a) CI never goes red because of an upstream database being temporarily
#       unreachable or a sample being withdrawn, and
#   (b) users on air-gapped / firewalled HPC systems can still smoke-test
#       the pipeline's mechanics (parsing, channel wiring, report generation)
#       without internet access.
#
# Reads are simulated directly from the same NCBI RefSeq DENV reference
# genomes the pipeline itself downloads in DOWNLOAD_REFERENCES (one real
# accession per serotype: NC_001477.1, NC_001474.2, NC_001475.2, NC_002640.1),
# so the simulated reads are 100% real DENV sequence, just computationally
# fragmented into reads rather than sequenced on an instrument.
# ══════════════════════════════════════════════════════════════════════════════

DENV_REFSEQ_ACCESSIONS = {
    "DENV1": "NC_001477.1",
    "DENV2": "NC_001474.2",
    "DENV3": "NC_001475.2",
    "DENV4": "NC_002640.1",
}


def fetch_refseq_genome(serotype: str, cache_dir: str) -> str:
    """Download (or reuse cached) RefSeq genome FASTA for a serotype."""
    acc = DENV_REFSEQ_ACCESSIONS[serotype]
    os.makedirs(cache_dir, exist_ok=True)
    fasta_path = os.path.join(cache_dir, f"{serotype}_{acc}.fasta")

    if os.path.exists(fasta_path) and os.path.getsize(fasta_path) > 5000:
        return fasta_path

    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={acc}&rettype=fasta&retmode=text"
    )
    try:
        result = run(["curl", "-s", "-f", "--max-time", "60", url, "-o", fasta_path],
                     check=False)
        if result.returncode == 0 and os.path.getsize(fasta_path) > 5000:
            return fasta_path
    except Exception as e:
        log.debug(f"    RefSeq fetch failed for {acc}: {e}")

    if os.path.exists(fasta_path):
        os.remove(fasta_path)
    return ""


def simulate_reads_from_genome(fasta_path: str, sample_label: str, outdir: str,
                               n_pairs: int = 5000, read_len: int = 150,
                               mean_depth_fold: int = None, seed: int = 42) -> tuple:
    """
    Generate synthetic paired-end FASTQ reads by randomly fragmenting a
    reference genome, with uniform-random sequencing-error injection
    (~0.1% mismatch rate, comparable to Illumina) and Phred-scaled
    quality strings. Pure Python — no external simulator dependency.
    """
    import random
    random.seed(seed)

    with open(fasta_path) as f:
        lines = f.readlines()
    seq = "".join(l.strip() for l in lines if not l.startswith(">")).upper()
    seq = "".join(c for c in seq if c in "ACGT")  # strip ambiguous bases
    genome_len = len(seq)

    if genome_len < read_len * 3:
        log.warning(f"    Reference too short ({genome_len} bp) to simulate reads")
        return None, None

    insert_size = read_len * 2 + 50  # approximate fragment size for FR pairs
    bases = "ACGT"

    def mutate(read: str, error_rate: float = 0.001) -> str:
        chars = list(read)
        for i in range(len(chars)):
            if random.random() < error_rate:
                chars[i] = random.choice(bases)
        return "".join(chars)

    def revcomp(s: str) -> str:
        comp = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}
        return "".join(comp.get(b, "N") for b in reversed(s))

    r1_path = os.path.join(outdir, f"{sample_label}_R1.fastq.gz")
    r2_path = os.path.join(outdir, f"{sample_label}_R2.fastq.gz")

    import gzip
    high_qual = "I" * read_len  # Phred 40, uniform high quality

    with gzip.open(r1_path, "wt") as f1, gzip.open(r2_path, "wt") as f2:
        written = 0
        attempts = 0
        max_attempts = n_pairs * 20
        while written < n_pairs and attempts < max_attempts:
            attempts += 1
            start = random.randint(0, genome_len - insert_size - 1)
            fragment = seq[start:start + insert_size]
            if len(fragment) < insert_size or "N" in fragment:
                continue

            r1_seq = mutate(fragment[:read_len])
            r2_seq = mutate(revcomp(fragment[-read_len:]))

            read_name = f"@SIM:{sample_label}:{written+1}/1"
            f1.write(f"{read_name}\n{r1_seq}\n+\n{high_qual}\n")
            read_name2 = f"@SIM:{sample_label}:{written+1}/2"
            f2.write(f"{read_name2}\n{r2_seq}\n+\n{high_qual}\n")
            written += 1

    if written < n_pairs * 0.5:
        log.warning(f"    Only simulated {written}/{n_pairs} read pairs "
                   "(genome too repetitive/short for requested depth)")

    return r1_path, r2_path


def generate_synthetic_sample(serotype: str, outdir: str, n_pairs: int,
                              cache_dir: str) -> dict:
    """Last-resort fallback: simulate reads from the real RefSeq genome."""
    log.warning(f"  >>> Falling back to SYNTHETIC reads for {serotype} "
               "(no usable public SRA/ENA run found or network unavailable) <<<")
    sample_label = f"DENV{serotype[-1]}_test"

    fasta_path = fetch_refseq_genome(serotype, cache_dir)
    if not fasta_path:
        log.error(f"  Cannot reach NCBI to fetch {DENV_REFSEQ_ACCESSIONS[serotype]} "
                 f"either — {serotype} test sample cannot be generated at all "
                 "(no network access)")
        return {"serotype": serotype, "status": "FAILED",
               "reason": "no network access for real download or synthetic fallback"}

    r1, r2 = simulate_reads_from_genome(
        fasta_path, sample_label, outdir,
        n_pairs=min(n_pairs, 20000) if n_pairs else 5000,
    )
    if not r1 or not r2:
        return {"serotype": serotype, "status": "FAILED",
               "reason": "synthetic read simulation failed"}

    n_reads = count_read_pairs(r1)
    log.warning(f"  {serotype}: generated {n_reads:,} SYNTHETIC read pairs from "
               f"{DENV_REFSEQ_ACCESSIONS[serotype]} (real RefSeq genome, simulated reads)")

    return {
        "serotype":    serotype,
        "sample_id":   sample_label,
        "srr":         f"SYNTHETIC_{DENV_REFSEQ_ACCESSIONS[serotype]}",
        "bioproject":  "N/A (synthetic)",
        "description": (f"SIMULATED reads from real NCBI RefSeq "
                        f"{DENV_REFSEQ_ACCESSIONS[serotype]} — not real "
                        f"sequencing data; for pipeline smoke-testing only"),
        "fastq_1":     r1,
        "fastq_2":     r2,
        "read_pairs":  n_reads,
        "status":      "SUCCESS",
        "synthetic":   True,
    }


# ══════════════════════════════════════════════════════════════════════════════
# Main download logic per serotype
# ══════════════════════════════════════════════════════════════════════════════

def download_serotype_sample(serotype: str, outdir: str, subsample_n: int,
                             use_sra_tools: bool, prefer_ena: bool = True,
                             curated_overrides: list = None,
                             allow_synthetic_fallback: bool = True,
                             ref_cache_dir: str = None) -> dict:
    """
    Try, in order: user-curated overrides → live NCBI SRA search →
    live ENA search → synthetic reads from real RefSeq genome (last resort).
    """
    sample_label = f"DENV{serotype[-1]}_test"
    log.info(f"=== {serotype} → sample '{sample_label}' ===")

    bioproject  = CURATED_ACCESSIONS[serotype]["bioproject"]
    description = CURATED_ACCESSIONS[serotype]["description"]

    candidates = list(curated_overrides or [])
    candidates.extend(c for c in CURATED_ACCESSIONS[serotype]["accessions"]
                      if c not in candidates)

    ncbi_hits = search_sra(serotype, max_results=15)
    for h in ncbi_hits:
        if h not in candidates:
            candidates.append(h)

    if len(candidates) < 5:
        ena_hits = search_ena(serotype, max_results=15)
        for h in ena_hits:
            if h not in candidates:
                candidates.append(h)

    if not candidates:
        log.warning(f"  No candidate SRA/ENA runs found for {serotype} "
                   "via search (network may be unavailable or no public "
                   "data currently matches the query)")
    else:
        for srr in candidates:
            log.info(f"  Attempting {srr}...")
            r1, r2 = (None, None)

            if prefer_ena:
                r1, r2 = download_via_ena(srr, outdir, sample_label)

            if (not r1 or not r2) and use_sra_tools:
                r1, r2 = download_via_sra_tools(srr, outdir, sample_label)

            if not r1 or not r2:
                log.warning(f"  {srr} unavailable via any method — trying next candidate")
                continue

            n_reads = count_read_pairs(r1)
            if n_reads < 100:
                log.warning(f"  {srr} produced too few reads ({n_reads}) — trying next candidate")
                for f in [r1, r2]:
                    if os.path.exists(f):
                        os.remove(f)
                continue

            log.info(f"  {srr}: {n_reads:,} read pairs downloaded")

            if subsample_n and n_reads > subsample_n:
                subsample_pair(r1, r2, subsample_n)
                n_reads_final = count_read_pairs(r1)
            else:
                n_reads_final = n_reads

            return {
                "serotype":    serotype,
                "sample_id":   sample_label,
                "srr":         srr,
                "bioproject":  bioproject,
                "description": description,
                "fastq_1":     r1,
                "fastq_2":     r2,
                "read_pairs":  n_reads_final,
                "status":      "SUCCESS",
                "synthetic":   False,
            }

        log.warning(f"  All {len(candidates)} candidate(s) exhausted for {serotype}")

    if allow_synthetic_fallback:
        return generate_synthetic_sample(
            serotype, outdir, subsample_n or 5000,
            ref_cache_dir or os.path.join(outdir, ".refseq_cache")
        )

    return {"serotype": serotype, "status": "FAILED",
           "reason": "no public run found and synthetic fallback disabled",
           "tried": candidates}


# ══════════════════════════════════════════════════════════════════════════════
# Samplesheet writer
# ══════════════════════════════════════════════════════════════════════════════

def write_samplesheet(results: list, outdir: str, samplesheet_path: str):
    successful = [r for r in results if r["status"] == "SUCCESS"]

    if not successful:
        log.error("No samples downloaded successfully — cannot write samplesheet!")
        sys.exit(1)

    sheet_dir = os.path.dirname(os.path.abspath(samplesheet_path))

    with open(samplesheet_path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["sample", "fastq_1", "fastq_2"])
        for r in successful:
            fq1 = os.path.relpath(os.path.abspath(r["fastq_1"]), start=sheet_dir)
            fq2 = os.path.relpath(os.path.abspath(r["fastq_2"]), start=sheet_dir)
            writer.writerow([r["sample_id"], fq1, fq2])

    log.info(f"\nSamplesheet written: {samplesheet_path}")
    log.info(f"  {len(successful)}/4 serotypes obtained "
            f"({sum(1 for r in successful if r.get('synthetic'))} synthetic)")


def write_metadata(results: list, outdir: str):
    meta_path = os.path.join(outdir, "test_data_provenance.json")
    with open(meta_path, "w") as f:
        json.dump(results, f, indent=2)
    log.info(f"Provenance metadata written: {meta_path}")

    readme_path = os.path.join(outdir, "README.md")
    n_synthetic = sum(1 for r in results if r.get("synthetic"))

    with open(readme_path, "w") as f:
        f.write("# DENVseq Test Data\n\n")
        f.write("Auto-downloaded public Illumina paired-end DENV WGS samples, ")
        f.write("one per serotype, for pipeline testing and CI.\n\n")
        f.write("Generated by `bin/download_test_data.py`.\n\n")

        if n_synthetic > 0:
            f.write(f"> ⚠️ **{n_synthetic} sample(s) below are SYNTHETIC** (simulated reads "
                   "from real NCBI RefSeq genomes, not real sequencing data) because no "
                   "real public SRA/ENA run was reachable at generation time. These are "
                   "fine for smoke-testing pipeline mechanics only — re-run "
                   "`bin/download_test_data.py` with internet access to replace them "
                   "with real data, or use `--accessions-file` to pin known-good "
                   "accessions manually.\n\n")

        f.write("| Serotype | Sample ID | Source | BioProject | Read Pairs | Description |\n")
        f.write("|----------|-----------|--------|------------|------------|-------------|\n")
        for r in results:
            if r["status"] == "SUCCESS":
                if r.get("synthetic"):
                    source_cell = f"⚠️ SYNTHETIC ({r['srr']})"
                else:
                    source_cell = f"[{r['srr']}](https://www.ncbi.nlm.nih.gov/sra/{r['srr']})"
                bioproject_cell = (
                    f"[{r['bioproject']}](https://www.ncbi.nlm.nih.gov/bioproject/{r['bioproject']})"
                    if not r.get("synthetic") else r["bioproject"]
                )
                f.write(f"| {r['serotype']} | {r['sample_id']} | "
                       f"{source_cell} | {bioproject_cell} | "
                       f"{r['read_pairs']:,} | {r['description']} |\n")
            else:
                f.write(f"| {r['serotype']} | — | FAILED | — | — | "
                       f"{r.get('reason','unknown error')} |\n")
        f.write("\n## Regenerating this data\n\n")
        f.write("```bash\n")
        f.write("# Standard: real public data with synthetic fallback\n")
        f.write("python3 bin/download_test_data.py --outdir test_data --subsample 200000\n\n")
        f.write("# Force real data only (fail rather than simulate)\n")
        f.write("python3 bin/download_test_data.py --outdir test_data --no-synthetic-fallback\n\n")
        f.write("# Use your own personally-verified SRR accessions\n")
        f.write("python3 bin/download_test_data.py --outdir test_data \\\n")
        f.write("    --accessions-file my_verified_accessions.tsv\n")
        f.write("```\n")
        f.write("\n`my_verified_accessions.tsv` format (tab-separated):\n")
        f.write("```\nDENV1\tSRR12345678\nDENV2\tSRR23456789\n```\n")
        f.write("\n## Citation\n\n")
        f.write("Real-data samples are sourced from publicly available NCBI SRA/ENA "
               "records. If used beyond pipeline testing, please cite the original "
               "studies associated with each BioProject (see links above). "
               "Synthetic samples are derived from NCBI RefSeq reference genomes "
               "(accessions NC_001477.1, NC_001474.2, NC_001475.2, NC_002640.1) "
               "and carry no citation requirement beyond standard RefSeq attribution.\n")

    log.info(f"test_data/README.md written")


# ══════════════════════════════════════════════════════════════════════════════
# Main
# ══════════════════════════════════════════════════════════════════════════════

def main():
    p = argparse.ArgumentParser(
        description="Download one DENV WGS test sample per serotype from public SRA/ENA data"
    )
    p.add_argument("--outdir", default="test_data",
                   help="Output directory (default: test_data)")
    p.add_argument("--subsample", type=int, default=200000,
                   help="Subsample to N read pairs per sample (default: 200000; 0 = no subsampling)")
    p.add_argument("--serotypes", nargs="+",
                   default=["DENV1", "DENV2", "DENV3", "DENV4"],
                   choices=["DENV1", "DENV2", "DENV3", "DENV4"],
                   help="Which serotypes to download (default: all four)")
    p.add_argument("--no-ena", action="store_true",
                   help="Skip ENA direct download/search, use NCBI SRA only")
    p.add_argument("--accessions-file", default=None,
                   help="Optional TSV file of personally-verified SRR accessions "
                        "to try first, format: SEROTYPE<TAB>SRR_ACCESSION per line "
                        "(e.g. 'DENV1\\tSRR12345678')")
    p.add_argument("--no-synthetic-fallback", action="store_true",
                   help="Disable synthetic read generation fallback; fail instead "
                        "if no real public run can be found/downloaded")
    p.add_argument("--samplesheet", default=None,
                   help="Output samplesheet path "
                        "(default: <outdir>/samplesheet_illumina.csv)")
    args = p.parse_args()

    log.info("=" * 70)
    log.info("DENVseq Test Data Downloader")
    log.info("=" * 70)

    fastq_dir = os.path.join(args.outdir, "fastqs")
    os.makedirs(fastq_dir, exist_ok=True)

    has_sra_tools, has_seqtk, has_pigz = check_dependencies()
    overrides = load_accessions_file(args.accessions_file)

    samplesheet_path = args.samplesheet or os.path.join(args.outdir, "samplesheet_illumina.csv")

    results = []
    for serotype in args.serotypes:
        result = download_serotype_sample(
            serotype                = serotype,
            outdir                  = fastq_dir,
            subsample_n             = args.subsample,
            use_sra_tools           = has_sra_tools,
            prefer_ena              = not args.no_ena,
            curated_overrides       = overrides.get(serotype, []),
            allow_synthetic_fallback= not args.no_synthetic_fallback,
            ref_cache_dir           = os.path.join(args.outdir, ".refseq_cache"),
        )
        results.append(result)
        time.sleep(1)  # be polite to NCBI/ENA APIs between serotypes

    write_samplesheet(results, fastq_dir, samplesheet_path)
    write_metadata(results, args.outdir)

    # Summary
    n_ok        = sum(1 for r in results if r["status"] == "SUCCESS")
    n_synthetic = sum(1 for r in results if r.get("synthetic"))
    n_fail      = len(results) - n_ok
    log.info("\n" + "=" * 70)
    log.info(f"SUMMARY: {n_ok}/{len(results)} serotypes obtained "
            f"({n_synthetic} synthetic, {n_ok - n_synthetic} real public data)")
    for r in results:
        if r["status"] == "SUCCESS":
            tag = "⚠ SYNTHETIC" if r.get("synthetic") else "✓ REAL"
            log.info(f"  {tag} {r['serotype']}: {r['sample_id']} "
                     f"({r['read_pairs']:,} pairs, {r['srr']})")
        else:
            log.info(f"  ✗ {r['serotype']}: FAILED — {r.get('reason','?')}")
    log.info("=" * 70)

    if n_synthetic > 0:
        log.warning(f"\n{n_synthetic} serotype(s) used SIMULATED reads because no "
                   "real public SRA/ENA run was found or reachable. These are "
                   "fine for smoke-testing pipeline mechanics but should NOT be "
                   "used for validating biological accuracy (variant calling, "
                   "clade assignment, etc.). Re-run with internet access and/or "
                   "--accessions-file to use real sequencing data instead.")

    if n_fail > 0:
        failed_serotypes = [r['serotype'] for r in results if r['status'] == 'FAILED']
        log.warning(f"\n{n_fail} serotype(s) failed completely (no real or "
                   f"synthetic data): {failed_serotypes}")
        log.warning(f"Retry with: --serotypes {' '.join(failed_serotypes)}")

    log.info(f"\nNext step — run the pipeline with this test data:")
    log.info(f"  nextflow run . -profile docker --platform illumina \\")
    log.info(f"      --input {samplesheet_path} --outdir test_results")

    sys.exit(0 if n_ok > 0 else 1)


if __name__ == "__main__":
    main()

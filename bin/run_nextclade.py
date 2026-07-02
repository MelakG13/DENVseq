#!/usr/bin/env python3
"""
run_nextclade.py — DENV-WGS Step 12
Assigns DENV genotype and clade using Nextclade with auto-downloaded datasets.
Falls back to BLAST-based classification if Nextclade datasets unavailable.
"""

import argparse, json, logging, os, subprocess, sys, tempfile
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# Nextclade dataset names for each DENV serotype
NEXTCLADE_DATASETS = {
    "DENV1": "dengue_1",
    "DENV2": "dengue_2",
    "DENV3": "dengue_3",
    "DENV4": "dengue_4",
}


def download_nextclade_dataset(serotype: str, outdir: str) -> bool:
    dataset_name = NEXTCLADE_DATASETS.get(serotype)
    if not dataset_name:
        log.error(f"No Nextclade dataset for {serotype}")
        return False

    dataset_dir = os.path.join(outdir, serotype)
    if os.path.exists(dataset_dir) and os.path.exists(
            os.path.join(dataset_dir, "reference.fasta")):
        log.info(f"  Dataset already exists: {dataset_dir}")
        return True

    os.makedirs(dataset_dir, exist_ok=True)
    log.info(f"  Downloading Nextclade dataset: {dataset_name}...")
    try:
        result = subprocess.run(
            ["nextclade", "dataset", "get",
             "--name", dataset_name,
             "--output-dir", dataset_dir],
            capture_output=True, text=True, timeout=300
        )
        if result.returncode == 0:
            log.info(f"  Dataset downloaded: {dataset_dir}")
            return True
        else:
            log.warning(f"  Nextclade dataset download failed: {result.stderr}")
            return False
    except Exception as e:
        log.warning(f"  Nextclade download error: {e}")
        return False


def run_nextclade(fasta: str, dataset_dir: str, sample: str,
                  output_json: str, output_tsv: str, output_tree: str,
                  threads: int) -> bool:
    log.info(f"  Running Nextclade for {sample}...")
    try:
        result = subprocess.run(
            ["nextclade", "run",
             "--input-dataset",    dataset_dir,
             "--output-json",      output_json,
             "--output-tsv",       output_tsv,
             "--output-tree",      output_tree,
             "--jobs",             str(threads),
             "--silent",
             fasta],
            capture_output=True, text=True, timeout=300
        )
        if result.returncode == 0:
            log.info("  Nextclade completed successfully")
            return True
        else:
            log.warning(f"  Nextclade failed: {result.stderr[:500]}")
            return False
    except Exception as e:
        log.warning(f"  Nextclade error: {e}")
        return False


def parse_nextclade_tsv(tsv_path: str) -> dict:
    """Parse Nextclade TSV and extract key fields."""
    if not os.path.exists(tsv_path):
        return {}
    with open(tsv_path) as f:
        lines = f.readlines()
    if len(lines) < 2:
        return {}
    headers = lines[0].strip().split("\t")
    values  = lines[1].strip().split("\t")
    row = dict(zip(headers, values))

    return {
        "clade"             : row.get("clade", "unknown"),
        "subclade"          : row.get("subclade", ""),
        "genotype"          : row.get("genotype", row.get("clade", "unknown")),
        "qc_overall_status" : row.get("qc.overallStatus", "unknown"),
        "total_substitutions": row.get("totalSubstitutions", "0"),
        "total_deletions"   : row.get("totalDeletions", "0"),
        "total_insertions"  : row.get("totalInsertions", "0"),
        "total_frame_shifts": row.get("totalFrameShifts", "0"),
        "aa_substitutions"  : row.get("aaSubstitutions", ""),
        "aa_deletions"      : row.get("aaDeletions", ""),
        "coverage"          : row.get("coverage", ""),
        "divergence"        : row.get("divergence", ""),
        "nearest_reference" : row.get("nearestNodeName", ""),
        "nearest_node"      : row.get("nearestNodeName", ""),
    }


def blast_fallback_clade(fasta: str, refs_dir: str, sample: str,
                          serotype: str) -> dict:
    """
    Fallback: BLAST-based clade assignment using representative sequences.
    Uses genotype-representative sequences from NCBI.
    """
    log.info("  Using BLAST fallback for clade assignment...")
    ref_file = os.path.join(refs_dir, f"{serotype}.fasta")
    if not os.path.exists(ref_file):
        return {"clade": "unknown", "method": "BLAST_fallback_failed"}

    with tempfile.TemporaryDirectory() as tmp:
        db = os.path.join(tmp, "ref_db")
        subprocess.run(["makeblastdb", "-in", ref_file, "-dbtype", "nucl",
                        "-out", db], capture_output=True)
        blast_out = os.path.join(tmp, "blast.txt")
        subprocess.run([
            "blastn", "-query", fasta, "-db", db,
            "-outfmt", "6 qseqid sseqid pident length evalue bitscore",
            "-max_target_seqs", "5", "-out", blast_out
        ], capture_output=True)

        if os.path.exists(blast_out) and os.path.getsize(blast_out) > 0:
            with open(blast_out) as f:
                line = f.readline().strip().split("\t")
                if len(line) >= 4:
                    return {
                        "clade":          "unknown",
                        "genotype":       "unknown",
                        "pident":         float(line[2]),
                        "alignment_len":  int(line[3]),
                        "method":         "BLAST_fallback",
                        "qc_overall_status": "incomplete",
                    }
    return {"clade": "unknown", "method": "failed"}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fasta",          required=True)
    p.add_argument("--serotype-json",  required=True)
    p.add_argument("--nextclade-db",   required=True)
    p.add_argument("--sample",         required=True)
    p.add_argument("--output-json",    required=True)
    p.add_argument("--output-tsv",     required=True)
    p.add_argument("--output-tree",    required=True)
    p.add_argument("--threads",        type=int, default=4)
    args = p.parse_args()

    log.info(f"=== Clade Assignment: {args.sample} ===")

    with open(args.serotype_json) as f:
        serotype_data = json.load(f)
    serotype = serotype_data.get("serotype", "DENV1")
    log.info(f"  Serotype: {serotype}")

    os.makedirs(os.path.dirname(args.output_json), exist_ok=True)

    # Download dataset if needed
    dataset_dir    = os.path.join(args.nextclade_db, serotype)
    dataset_ok     = download_nextclade_dataset(serotype, args.nextclade_db)

    clade_result   = {}
    method         = "Nextclade"

    if dataset_ok:
        nc_ok = run_nextclade(
            fasta       = args.fasta,
            dataset_dir = dataset_dir,
            sample      = args.sample,
            output_json = args.output_json,
            output_tsv  = args.output_tsv,
            output_tree = args.output_tree,
            threads     = args.threads,
        )
        if nc_ok:
            clade_result = parse_nextclade_tsv(args.output_tsv)
        else:
            dataset_ok = False

    if not dataset_ok or not clade_result:
        log.warning("  Nextclade unavailable — using BLAST fallback")
        method       = "BLAST"
        clade_result = blast_fallback_clade(
            args.fasta, os.path.dirname(args.nextclade_db),
            args.sample, serotype
        )
        # Write stub files
        with open(args.output_json, "w") as f:
            json.dump({"seqName": args.sample, **clade_result}, f, indent=2)
        with open(args.output_tsv, "w") as f:
            f.write("seqName\tclade\tqc.overallStatus\n")
            f.write(f"{args.sample}\t{clade_result.get('clade','unknown')}\t{clade_result.get('qc_overall_status','incomplete')}\n")
        with open(args.output_tree, "w") as f:
            json.dump({}, f)

    clade_result["sample_id"]   = args.sample
    clade_result["serotype"]    = serotype
    clade_result["method"]      = method

    log.info(f"  Clade/Genotype: {clade_result.get('clade','?')} / {clade_result.get('genotype','?')}")
    log.info(f"  QC status: {clade_result.get('qc_overall_status','?')}")

    # Write enriched summary (overwrite the Nextclade JSON with our summary)
    summary_path = args.output_json.replace(".json", "_summary.json")
    with open(summary_path, "w") as f:
        json.dump(clade_result, f, indent=2)

    log.info("Clade assignment complete.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
genome_quality_assessment.py — DENV-WGS Step 11
Assigns genome quality categories and generates detailed QC reports.
"""

import argparse, json, logging, os, sys
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

DENV_REF_LENGTHS = {
    "DENV1": 10735, "DENV2": 10723,
    "DENV3": 10707, "DENV4": 10649,
}


def parse_fasta(fpath: str) -> dict:
    seqs = {}
    current = None
    with open(fpath) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                current = line[1:].split()[0]
                seqs[current] = []
            elif current:
                seqs[current].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def assess_genome(sample: str, fasta_path: str, cov_stats: dict,
                  hq_thr: float, mq_thr: float, min_cov: float) -> dict:
    seqs = parse_fasta(fasta_path)
    if not seqs:
        return {"sample_id": sample, "quality_category": "FAILED",
                "reason": "No sequences in FASTA"}

    seq = list(seqs.values())[0]
    genome_len = len(seq)
    n_count    = seq.count("N")
    n_pct      = n_count / genome_len * 100 if genome_len > 0 else 100
    completeness = (genome_len - n_count) / genome_len * 100

    # Determine serotype from header
    header = list(seqs.keys())[0]
    serotype = None
    for st in DENV_REF_LENGTHS:
        if st in header:
            serotype = st
            break

    ref_len = DENV_REF_LENGTHS.get(serotype, 10723) if serotype else 10723
    completeness_vs_ref = (genome_len - n_count) / ref_len * 100

    mean_cov   = cov_stats.get("mean_depth", 0)
    breadth10  = cov_stats.get("breadth_10x", 0)
    breadth1   = cov_stats.get("breadth_1x",  0)

    # Quality category assignment
    reasons = []
    if completeness_vs_ref >= hq_thr and mean_cov >= min_cov and breadth10 >= 90:
        category = "HIGH_QUALITY"
    elif completeness_vs_ref >= mq_thr and mean_cov >= 10 and breadth10 >= 70:
        category = "MEDIUM_QUALITY"
        if completeness_vs_ref < hq_thr:
            reasons.append(f"Completeness {completeness_vs_ref:.1f}% < {hq_thr}%")
        if mean_cov < min_cov:
            reasons.append(f"Mean coverage {mean_cov:.1f}x < {min_cov}x")
    elif completeness_vs_ref >= 50:
        category = "LOW_QUALITY"
        reasons.append(f"Completeness {completeness_vs_ref:.1f}% < {mq_thr}%")
    else:
        category = "FAILED"
        reasons.append(f"Completeness {completeness_vs_ref:.1f}% too low")

    # Additional flags
    flags = []
    if n_pct > 20:
        flags.append("HIGH_N_CONTENT")
    if mean_cov < 30:
        flags.append("LOW_COVERAGE")
    if breadth10 < 80:
        flags.append("POOR_GENOME_BREADTH")
    if cov_stats.get("cv_depth", 0) > 2.0:
        flags.append("UNEVEN_COVERAGE")

    return {
        "sample_id"              : sample,
        "serotype"               : serotype,
        "genome_length"          : genome_len,
        "reference_length"       : ref_len,
        "n_count"                : n_count,
        "n_percent"              : round(n_pct, 2),
        "completeness_pct"       : round(completeness, 2),
        "completeness_vs_ref_pct": round(completeness_vs_ref, 2),
        "mean_coverage"          : round(mean_cov, 2),
        "median_coverage"        : cov_stats.get("median_depth", 0),
        "breadth_1x"             : round(breadth1, 2),
        "breadth_10x"            : round(breadth10, 2),
        "breadth_20x"            : cov_stats.get("breadth_20x", 0),
        "breadth_100x"           : cov_stats.get("breadth_100x", 0),
        "quality_category"       : category,
        "quality_flags"          : flags,
        "fail_reasons"           : reasons,
        "passes_qc"              : category in ("HIGH_QUALITY", "MEDIUM_QUALITY"),
    }


def write_text_report(result: dict, outpath: str):
    cat_symbol = {
        "HIGH_QUALITY"   : "✓ HIGH QUALITY",
        "MEDIUM_QUALITY" : "~ MEDIUM QUALITY",
        "LOW_QUALITY"    : "! LOW QUALITY",
        "FAILED"         : "✗ FAILED",
    }
    with open(outpath, "w") as f:
        f.write(f"Genome Quality Report — {result['sample_id']}\n")
        f.write("=" * 60 + "\n")
        f.write(f"Quality Category  : {cat_symbol.get(result['quality_category'], result['quality_category'])}\n")
        f.write(f"Serotype          : {result.get('serotype', 'Unknown')}\n\n")
        f.write("── Genome Metrics ──────────────────────────────────\n")
        f.write(f"  Genome length      : {result['genome_length']:,} bp\n")
        f.write(f"  Reference length   : {result['reference_length']:,} bp\n")
        f.write(f"  N count            : {result['n_count']:,} ({result['n_percent']:.1f}%)\n")
        f.write(f"  Completeness       : {result['completeness_pct']:.1f}%\n")
        f.write(f"  vs Reference       : {result['completeness_vs_ref_pct']:.1f}%\n\n")
        f.write("── Coverage Metrics ─────────────────────────────────\n")
        f.write(f"  Mean depth         : {result['mean_coverage']:.1f}x\n")
        f.write(f"  Median depth       : {result['median_coverage']:.1f}x\n")
        f.write(f"  Breadth ≥1x        : {result['breadth_1x']:.1f}%\n")
        f.write(f"  Breadth ≥10x       : {result['breadth_10x']:.1f}%\n")
        f.write(f"  Breadth ≥20x       : {result['breadth_20x']:.1f}%\n")
        f.write(f"  Breadth ≥100x      : {result['breadth_100x']:.1f}%\n\n")
        if result["quality_flags"]:
            f.write(f"── Flags: {', '.join(result['quality_flags'])}\n\n")
        if result["fail_reasons"]:
            f.write(f"── Fail Reasons: {'; '.join(result['fail_reasons'])}\n")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fasta",           required=True)
    p.add_argument("--depth",           required=True)
    p.add_argument("--cov-stats",       required=True)
    p.add_argument("--sample",          required=True)
    p.add_argument("--hq-threshold",    type=float, default=95.0)
    p.add_argument("--mq-threshold",    type=float, default=80.0)
    p.add_argument("--min-coverage",    type=float, default=20.0)
    p.add_argument("--output-json",     required=True)
    p.add_argument("--output-report",   required=True)
    args = p.parse_args()

    with open(args.cov_stats) as f:
        cov_stats = json.load(f)

    result = assess_genome(
        sample    = args.sample,
        fasta_path= args.fasta,
        cov_stats = cov_stats,
        hq_thr    = args.hq_threshold,
        mq_thr    = args.mq_threshold,
        min_cov   = args.min_coverage,
    )

    log.info(f"Quality: {result['quality_category']}")
    log.info(f"Completeness vs ref: {result['completeness_vs_ref_pct']:.1f}%")
    log.info(f"Mean coverage: {result['mean_coverage']:.1f}x")

    os.makedirs(os.path.dirname(args.output_json),    exist_ok=True)
    os.makedirs(os.path.dirname(args.output_report),  exist_ok=True)

    with open(args.output_json, "w") as f:
        json.dump(result, f, indent=2)
    write_text_report(result, args.output_report)
    log.info(f"QC report written to {args.output_report}")


if __name__ == "__main__":
    main()

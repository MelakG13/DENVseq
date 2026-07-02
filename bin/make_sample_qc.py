#!/usr/bin/env python3
"""
make_sample_qc.py — DENVseq
Aggregates all per-sample JSON metrics into overall.qc.csv
(equivalent to MeaSeq's overall.qc.csv).
"""

import argparse, glob, json, logging, os, sys
import pandas as pd

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)


def load_json_dir(directory: str, pattern: str) -> dict:
    """Load all JSON files matching a pattern into {sample_id: dict}."""
    data = {}
    for fpath in glob.glob(os.path.join(directory, pattern)):
        try:
            with open(fpath) as f:
                d = json.load(f)
            sid = d.get("sample_id") or os.path.basename(fpath).split("_")[0]
            data[sid] = d
        except Exception as e:
            log.warning(f"  Could not load {fpath}: {e}")
    return data


def parse_fastp(fpath: str) -> dict:
    if not os.path.exists(fpath):
        return {}
    with open(fpath) as f:
        d = json.load(f)
    sm  = d.get("summary", {})
    bf  = sm.get("before_filtering", {})
    af  = sm.get("after_filtering",  {})
    ri  = bf.get("total_reads", 0)
    ro  = af.get("total_reads", 0)
    return {
        "raw_reads"           : ri,
        "trimmed_reads"       : ro,
        "pct_reads_retained"  : round(ro / ri * 100, 2) if ri > 0 else 0,
        "q30_before"          : round(bf.get("q30_rate", 0) * 100, 2),
        "q30_after"           : round(af.get("q30_rate", 0) * 100, 2),
        "gc_pct"              : round(af.get("gc_content", 0) * 100, 2),
    }


def parse_flagstat(fpath: str) -> dict:
    if not os.path.exists(fpath):
        return {}
    total = mapped = properly_paired = 0
    with open(fpath) as f:
        for line in f:
            if "in total"        in line: total          = int(line.split()[0])
            if "mapped"          in line and "%" not in line and "primary" not in line:
                mapped = int(line.split()[0])
            if "properly paired" in line: properly_paired = int(line.split()[0])
    return {
        "mapped_reads"     : mapped,
        "mapped_pct"       : round(mapped / total * 100, 2) if total > 0 else 0,
        "properly_paired"  : properly_paired,
        "pp_pct"           : round(properly_paired / total * 100, 2) if total > 0 else 0,
    }


def parse_nextclade_tsv(fpath: str) -> dict:
    """Parse a Nextclade TSV and retain dengue-relevant fields."""
    if not os.path.exists(fpath):
        return {}

    try:
        df = pd.read_csv(fpath, sep="\t")
        if len(df) == 0:
            return {}
        row = df.iloc[0]
        return {
            "clade": row.get("clade", ""),
            "subclade": row.get("subclade", ""),
            "genotype": row.get("genotype", row.get("clade", "")),
            "nextclade_qc": row.get("qc.overallStatus", ""),
            "aa_changes": row.get("aaSubstitutions", ""),
            "divergence": str(row.get("divergence", "")),
            "nearest_reference": str(row.get("nearestNodeName", "")),
        }
    except Exception as e:
        log.warning(f"  Nextclade TSV parse error: {e}")
        return {}


def main():
    p = argparse.ArgumentParser(description="Build overall.qc.csv for DENVseq")
    p.add_argument("--results-dir",    required=True)
    p.add_argument("--samples",        nargs="+", required=True)
    p.add_argument("--output-csv",     required=True)
    p.add_argument("--output-json",    default=None)
    args = p.parse_args()

    log.info(f"Building QC table for {len(args.samples)} samples...")
    rows = []

    for sample in args.samples:
        row = {"sample_id": sample}

        # Validation
        vf = os.path.join(args.results_dir, "validation", f"{sample}_validation.json")
        if os.path.exists(vf):
            with open(vf) as f:
                v = json.load(f)
            row["validation_status"] = v.get("status", "UNKNOWN")
            row["total_read_pairs"]  = v.get("total_read_pairs", 0)
        else:
            row["validation_status"] = "UNKNOWN"
            row["total_read_pairs"]  = 0

        # fastp
        ff = os.path.join(args.results_dir, "fastp", f"{sample}_fastp.json")
        row.update(parse_fastp(ff))

        # Hostile
        hf = os.path.join(args.results_dir, "hostile", f"{sample}_hostile_stats.json")
        if os.path.exists(hf):
            with open(hf) as f:
                h = json.load(f)
            row["host_reads_pct"]  = h.get("host_pct", 0)
            row["viral_reads"]     = h.get("reads_out", 0)
        else:
            row["host_reads_pct"]  = None
            row["viral_reads"]     = None

        # Kraken2
        kf = os.path.join(args.results_dir, "kraken2", f"{sample}.bracken")
        if os.path.exists(kf):
            denv_pct = 0.0
            with open(kf) as f:
                for line in f:
                    if "Dengue" in line or "dengue" in line:
                        parts = line.strip().split("\t")
                        if len(parts) >= 7:
                            try: denv_pct += float(parts[6])
                            except: pass
            row["denv_classified_pct"] = round(denv_pct, 2)
        else:
            row["denv_classified_pct"] = None

        # Serotype
        sf = os.path.join(args.results_dir, "serotyping", f"{sample}.serotype.json")
        if os.path.exists(sf):
            with open(sf) as f:
                s = json.load(f)
            row["serotype"]           = s.get("serotype", "unknown")
            row["serotype_confidence"]= s.get("confidence_pct", 0)
            row["mixed_infection"]    = s.get("mixed_infection", False)
        else:
            row["serotype"]           = "unknown"
            row["serotype_confidence"]= 0
            row["mixed_infection"]    = False

        # Mapping flagstat
        flagf = os.path.join(args.results_dir, "bwamem2", f"{sample}.flagstat")
        row.update(parse_flagstat(flagf))

        # Coverage (mosdepth summary)
        mf = os.path.join(args.results_dir, "mosdepth", f"{sample}.mosdepth.summary.txt")
        if os.path.exists(mf):
            with open(mf) as f:
                for line in f:
                    if not line.startswith("chrom"):
                        parts = line.strip().split("\t")
                        if len(parts) >= 4:
                            row["mean_depth"]   = round(float(parts[3]), 2)
                            break

        gf = os.path.join(args.results_dir, "genome_qc", f"{sample}.genome_qc.json")
        if os.path.exists(gf):
            with open(gf) as f:
                g = json.load(f)
            row["genome_length"]       = g.get("genome_length", 0)
            row["n_count"]             = g.get("n_count", 0)
            row["n_pct"]               = g.get("n_percent", 0)
            row["completeness_pct"]    = g.get("completeness_vs_ref_pct", 0)
            row["breadth_1x"]          = g.get("breadth_1x", 0)
            row["breadth_10x"]         = g.get("breadth_10x", 0)
            row["breadth_100x"]        = g.get("breadth_100x", 0)
            row["quality_category"]    = g.get("quality_category", "UNKNOWN")
            row["passes_qc"]           = g.get("passes_qc", False)
            row["quality_flags"]       = "; ".join(g.get("quality_flags", []))
        else:
            row["quality_category"] = "UNKNOWN"
            row["passes_qc"]        = False

        # Nextclade
        nf = os.path.join(args.results_dir, "nextclade", f"{sample}.nextclade.tsv")
        if os.path.exists(nf):
            nextclade_data = parse_nextclade_tsv(nf)
            row.update(nextclade_data)

        # Overall QC pass/fail
        row["overall_qc"] = (
            "PASS" if row.get("passes_qc") and
                      row.get("validation_status") == "PASS"
            else "FAIL"
        )

        rows.append(row)
        log.info(f"  {sample}: {row.get('quality_category','?')} | "
                 f"{row.get('serotype','?')} | "
                 f"QC: {row.get('overall_qc','?')}")

    df = pd.DataFrame(rows)

    # Reorder columns sensibly
    col_order = [
        "sample_id", "overall_qc", "validation_status", "serotype",
        "serotype_confidence", "mixed_infection",
        "raw_reads", "trimmed_reads", "pct_reads_retained",
        "q30_before", "q30_after", "gc_pct",
        "host_reads_pct", "viral_reads", "denv_classified_pct",
        "mapped_reads", "mapped_pct", "properly_paired", "pp_pct",
        "mean_depth", "genome_length", "n_count", "n_pct",
        "completeness_pct", "breadth_1x", "breadth_10x", "breadth_100x",
        "quality_category", "passes_qc", "quality_flags",
        "clade", "subclade", "genotype", "nextclade_qc",
        "divergence", "nearest_reference", "aa_changes", "total_read_pairs",
    ]
    existing_cols = [c for c in col_order if c in df.columns]
    extra_cols    = [c for c in df.columns if c not in col_order]
    df = df[existing_cols + extra_cols]

    os.makedirs(os.path.dirname(args.output_csv) if os.path.dirname(args.output_csv) else ".", exist_ok=True)
    df.to_csv(args.output_csv, index=False)
    log.info(f"QC table written: {args.output_csv} ({len(df)} samples)")

    if args.output_json:
        df.to_json(args.output_json, orient="records", indent=2)
        log.info(f"QC JSON written: {args.output_json}")

    # Print summary
    n_pass = (df["overall_qc"] == "PASS").sum()
    n_fail = len(df) - n_pass
    log.info(f"\nSummary: {n_pass} PASS / {n_fail} FAIL")
    if "serotype" in df.columns:
        for st, cnt in df["serotype"].value_counts().items():
            log.info(f"  {st}: {cnt} sample(s)")


if __name__ == "__main__":
    main()

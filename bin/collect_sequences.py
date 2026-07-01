#!/usr/bin/env python3
"""
collect_sequences.py — DENV-WGS (pre-MSA)
Collects passing consensus sequences + reference sequences and writes
a combined FASTA and manifest TSV for phylogenetic analysis.
"""

import argparse, json, logging, os, sys, csv
from pathlib import Path
from Bio import SeqIO

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

DENV_REFS = {
    "DENV1": "NC_001477.1", "DENV2": "NC_001474.2",
    "DENV3": "NC_001475.2", "DENV4": "NC_002640.1",
}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--consensus-dir",    required=True)
    p.add_argument("--refs-dir",         required=True)
    p.add_argument("--qc-dir",           required=True)
    p.add_argument("--min-completeness", type=float, default=80.0)
    p.add_argument("--output-fasta",     required=True)
    p.add_argument("--output-manifest",  required=True)
    args = p.parse_args()

    log.info("=== Collecting Sequences for Phylogeny ===")

    records   = []
    manifest  = []
    excluded  = []

    # Find all consensus FASTA files
    consensus_files = sorted(Path(args.consensus_dir).glob("*_consensus.fasta"))
    log.info(f"Found {len(consensus_files)} consensus files")

    for fasta_path in consensus_files:
        sample = fasta_path.name.replace("_consensus.fasta","")
        qc_path = Path(args.qc_dir) / f"{sample}_genome_qc.json"

        # Load QC
        qc = {}
        if qc_path.exists():
            with open(qc_path) as f:
                qc = json.load(f)

        completeness = qc.get("completeness_vs_ref_pct", 0)
        quality_cat  = qc.get("quality_category", "UNKNOWN")
        serotype     = qc.get("serotype", "unknown")
        passes_qc    = qc.get("passes_qc", False)

        if completeness < args.min_completeness or not passes_qc:
            log.warning(f"  EXCLUDED {sample}: completeness={completeness:.1f}% "
                        f"quality={quality_cat}")
            excluded.append({
                "sample_id":    sample,
                "reason":       f"completeness={completeness:.1f}% < {args.min_completeness}%",
                "quality":      quality_cat,
            })
            continue

        # Load sequence
        try:
            recs = list(SeqIO.parse(str(fasta_path), "fasta"))
            if not recs:
                log.warning(f"  EXCLUDED {sample}: empty FASTA")
                continue
            rec = recs[0]
            seq = str(rec.seq).upper()
            n_pct = seq.count("N") / len(seq) * 100 if seq else 100
        except Exception as e:
            log.warning(f"  EXCLUDED {sample}: parse error {e}")
            continue

        # Rename header for clarity
        new_id = f"{sample}|{serotype}"
        rec.id          = new_id
        rec.name        = new_id
        rec.description = f"{sample} {serotype} completeness={completeness:.1f}%"

        records.append(rec)
        manifest.append({
            "sequence_id":   new_id,
            "sample_id":     sample,
            "serotype":      serotype,
            "completeness":  completeness,
            "quality":       quality_cat,
            "n_percent":     round(n_pct, 2),
            "genome_length": len(seq),
            "is_sample":     True,
            "is_reference":  False,
        })
        log.info(f"  INCLUDED {sample}: {serotype} completeness={completeness:.1f}%")

    # Add reference sequences (one per serotype present in the run)
    serotypes_in_run = set(m["serotype"] for m in manifest)
    for serotype in sorted(serotypes_in_run):
        ref_fasta = Path(args.refs_dir) / f"{serotype}.fasta"
        if ref_fasta.exists():
            try:
                recs = list(SeqIO.parse(str(ref_fasta), "fasta"))
                if recs:
                    rec = recs[0]
                    acc = DENV_REFS.get(serotype, "")
                    new_id = f"REF_{serotype}|{acc}"
                    rec.id          = new_id
                    rec.name        = new_id
                    rec.description = f"RefSeq {serotype} {acc}"
                    records.append(rec)
                    manifest.append({
                        "sequence_id":   new_id,
                        "sample_id":     f"REF_{serotype}",
                        "serotype":      serotype,
                        "completeness":  100.0,
                        "quality":       "REFERENCE",
                        "n_percent":     0.0,
                        "genome_length": len(str(rec.seq)),
                        "is_sample":     False,
                        "is_reference":  True,
                    })
                    log.info(f"  Added reference: {serotype} ({acc})")
            except Exception as e:
                log.warning(f"  Could not load reference {serotype}: {e}")

    log.info(f"\nSummary: {len(records)} sequences ({len(manifest)-len(serotypes_in_run)} samples + "
             f"{len(serotypes_in_run)} references)")
    log.info(f"Excluded: {len(excluded)} samples")

    if not records:
        log.error("No sequences passed QC! Cannot build phylogeny.")
        # Write empty files
        with open(args.output_fasta, "w") as f:
            f.write("")
        with open(args.output_manifest, "w") as f:
            f.write("sequence_id\tsample_id\tserotype\tis_sample\n")
        sys.exit(0)

    # Write combined FASTA
    os.makedirs(os.path.dirname(args.output_fasta) if os.path.dirname(args.output_fasta) else ".", exist_ok=True)
    with open(args.output_fasta, "w") as f:
        SeqIO.write(records, f, "fasta")
    log.info(f"Combined FASTA: {args.output_fasta}")

    # Write manifest
    fields = ["sequence_id","sample_id","serotype","completeness","quality",
              "n_percent","genome_length","is_sample","is_reference"]
    with open(args.output_manifest, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(manifest)
    log.info(f"Manifest: {args.output_manifest}")

    if excluded:
        exc_path = args.output_manifest.replace(".tsv","_excluded.tsv")
        with open(exc_path, "w") as f:
            json.dump(excluded, f, indent=2)
        log.info(f"Excluded samples: {exc_path}")


if __name__ == "__main__":
    main()

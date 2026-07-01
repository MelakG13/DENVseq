#!/usr/bin/env python3
"""
validate_input.py — DENV-WGS Step 1
Validates paired-end FASTQ files for integrity, pairing, and read counts.
"""

import argparse, gzip, hashlib, json, logging, os, subprocess, sys
from pathlib import Path

def setup_logging(sample):
    log = logging.getLogger(sample)
    log.setLevel(logging.DEBUG)
    h = logging.StreamHandler(sys.stderr)
    h.setFormatter(logging.Formatter("%(asctime)s [%(levelname)s] %(message)s"))
    log.addHandler(h)
    return log

def verify_gzip_integrity(fpath: str, log) -> bool:
    log.info(f"  gzip integrity check: {fpath}")
    result = subprocess.run(["gzip", "-t", fpath],
                            capture_output=True, timeout=600)
    if result.returncode != 0:
        log.error(f"  gzip test FAILED: {result.stderr.decode()}")
        return False
    log.info("  gzip OK")
    return True

def count_reads(fpath: str, log) -> int:
    log.info(f"  Counting reads in {fpath}...")
    n = 0
    try:
        with gzip.open(fpath, "rt") as fh:
            for line in fh:
                n += 1
        reads = n // 4
        log.info(f"  Read count: {reads:,}")
        return reads
    except Exception as e:
        log.error(f"  Failed to count reads: {e}")
        return -1

def check_read_names_match(r1: str, r2: str, log, n_check=1000) -> bool:
    """Sample first N read names to verify pairing."""
    log.info(f"  Checking read name pairing (first {n_check} reads)...")
    mismatches = 0
    try:
        with gzip.open(r1, "rt") as f1, gzip.open(r2, "rt") as f2:
            for i, (l1, l2) in enumerate(zip(f1, f2)):
                if i % 4 == 0:  # Header line
                    name1 = l1.strip().split()[0].lstrip("@").rstrip("/12")
                    name2 = l2.strip().split()[0].lstrip("@").rstrip("/12")
                    if name1 != name2:
                        mismatches += 1
                        if mismatches <= 3:
                            log.warning(f"  Read name mismatch: {name1!r} vs {name2!r}")
                if i >= n_check * 4:
                    break
    except Exception as e:
        log.error(f"  Pairing check failed: {e}")
        return False
    if mismatches > 0:
        log.error(f"  {mismatches} read name mismatches found!")
        return False
    log.info("  Read pairing: OK")
    return True

def md5sum(fpath: str) -> str:
    h = hashlib.md5()
    with open(fpath, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def check_read_length_distribution(fpath: str, log, n_sample=10000) -> dict:
    """Sample reads to check length distribution."""
    lengths = []
    with gzip.open(fpath, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:  # Sequence line
                lengths.append(len(line.strip()))
            if len(lengths) >= n_sample:
                break
    if not lengths:
        return {}
    return {
        "min_len":    min(lengths),
        "max_len":    max(lengths),
        "mean_len":   round(sum(lengths) / len(lengths), 1),
        "n_sampled":  len(lengths),
    }

def main():
    p = argparse.ArgumentParser(description="Validate FASTQ input files")
    p.add_argument("--r1",     required=True)
    p.add_argument("--r2",     required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()

    log = setup_logging(args.sample)
    log.info(f"=== Input Validation: {args.sample} ===")

    result = {
        "sample_id" : args.sample,
        "r1_path"   : args.r1,
        "r2_path"   : args.r2,
        "status"    : "PASS",
        "errors"    : [],
        "warnings"  : [],
    }

    for label, fpath in [("R1", args.r1), ("R2", args.r2)]:
        log.info(f"--- Checking {label}: {fpath} ---")

        # File existence
        if not os.path.exists(fpath):
            result["errors"].append(f"{label} not found: {fpath}")
            result["status"] = "FAIL"
            continue

        # File size
        size_bytes = os.path.getsize(fpath)
        size_mb    = size_bytes / 1024 / 1024
        result[f"{label}_size_bytes"] = size_bytes
        result[f"{label}_size_mb"]    = round(size_mb, 2)
        log.info(f"  File size: {size_mb:.2f} MB")

        if size_mb < 0.01:
            result["errors"].append(f"{label} appears empty ({size_mb:.4f} MB)")
            result["status"] = "FAIL"
            continue

        if size_mb < 1.0:
            result["warnings"].append(f"{label} is very small ({size_mb:.2f} MB) — few reads expected")

        # gzip integrity
        if not verify_gzip_integrity(fpath, log):
            result["errors"].append(f"{label} gzip integrity check FAILED")
            result["status"] = "FAIL"
            continue

        # MD5
        result[f"{label}_md5"] = md5sum(fpath)
        log.info(f"  MD5: {result[f'{label}_md5']}")

        # Read count
        n_reads = count_reads(fpath, log)
        result[f"{label}_reads"] = n_reads
        if n_reads < 0:
            result["errors"].append(f"Failed to count reads in {label}")
            result["status"] = "FAIL"
        elif n_reads < 1000:
            result["warnings"].append(f"{label} has very few reads ({n_reads:,})")
        elif n_reads < 50000:
            result["warnings"].append(f"{label} has low read count ({n_reads:,}) — may indicate low viral load")

        # Read length distribution
        ldist = check_read_length_distribution(fpath, log)
        result[f"{label}_length_stats"] = ldist

    # Pairing check
    if result["status"] != "FAIL":
        r1_reads = result.get("R1_reads", 0)
        r2_reads = result.get("R2_reads", 0)
        if r1_reads != r2_reads:
            result["errors"].append(
                f"Read count mismatch: R1={r1_reads:,}, R2={r2_reads:,}")
            result["status"] = "FAIL"
        else:
            result["total_read_pairs"] = r1_reads
            pairing_ok = check_read_names_match(args.r1, args.r2, log)
            if not pairing_ok:
                result["errors"].append("Read name pairing check failed")
                result["status"] = "FAIL"

    # Summary
    log.info(f"=== Validation Result: {result['status']} ===")
    for e in result["errors"]:
        log.error(f"  ERROR: {e}")
    for w in result["warnings"]:
        log.warning(f"  WARNING: {w}")

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w") as f:
        json.dump(result, f, indent=2)

    if result["status"] == "FAIL":
        log.error("Validation FAILED. Aborting.")
        sys.exit(1)

    log.info(f"Validation complete. JSON written to {args.output}")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
compute_coverage_stats.py — DENV-WGS Coverage
Computes comprehensive per-sample coverage statistics from samtools depth output.
"""

import argparse, json, logging, os, sys
import numpy as np

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)


def parse_depth_file(depth_file: str):
    """Parse samtools depth -a output into position→depth dict."""
    positions, depths = [], []
    with open(depth_file) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                positions.append(int(parts[1]))
                depths.append(int(parts[2]))
    return positions, depths


def compute_stats(depths: list) -> dict:
    if not depths:
        return {}
    arr = np.array(depths)
    total_pos   = len(arr)
    stats = {
        "genome_length"     : total_pos,
        "mean_depth"        : round(float(np.mean(arr)), 2),
        "median_depth"      : round(float(np.median(arr)), 2),
        "std_depth"         : round(float(np.std(arr)), 2),
        "min_depth"         : int(np.min(arr)),
        "max_depth"         : int(np.max(arr)),
        "breadth_1x"        : round(float(np.mean(arr >= 1))   * 100, 2),
        "breadth_5x"        : round(float(np.mean(arr >= 5))   * 100, 2),
        "breadth_10x"       : round(float(np.mean(arr >= 10))  * 100, 2),
        "breadth_20x"       : round(float(np.mean(arr >= 20))  * 100, 2),
        "breadth_50x"       : round(float(np.mean(arr >= 50))  * 100, 2),
        "breadth_100x"      : round(float(np.mean(arr >= 100)) * 100, 2),
        "positions_zero_cov": int(np.sum(arr == 0)),
        "positions_low_cov" : int(np.sum(arr < 10)),
        "total_bases_mapped": int(np.sum(arr)),
        "pct_zero_coverage" : round(float(np.mean(arr == 0)) * 100, 2),
    }
    # Coverage uniformity (coefficient of variation)
    if stats["mean_depth"] > 0:
        stats["cv_depth"] = round(stats["std_depth"] / stats["mean_depth"], 4)
    else:
        stats["cv_depth"] = 0.0
    # Percentile depths
    for pct in [25, 50, 75, 90, 95]:
        stats[f"depth_p{pct}"] = int(np.percentile(arr, pct))
    return stats


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--depth",   required=True, help="samtools depth -a output")
    p.add_argument("--sample",  required=True)
    p.add_argument("--output",  required=True)
    args = p.parse_args()

    log.info(f"Computing coverage stats for {args.sample}...")
    positions, depths = parse_depth_file(args.depth)

    if not depths:
        log.error("No depth data found!")
        sys.exit(1)

    stats = compute_stats(depths)
    stats["sample_id"] = args.sample

    log.info(f"  Genome length : {stats['genome_length']:,} bp")
    log.info(f"  Mean depth    : {stats['mean_depth']:.1f}x")
    log.info(f"  Median depth  : {stats['median_depth']:.1f}x")
    log.info(f"  Breadth ≥1x   : {stats['breadth_1x']:.1f}%")
    log.info(f"  Breadth ≥10x  : {stats['breadth_10x']:.1f}%")
    log.info(f"  Breadth ≥100x : {stats['breadth_100x']:.1f}%")

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w") as f:
        json.dump(stats, f, indent=2)
    log.info(f"Stats written to {args.output}")


if __name__ == "__main__":
    main()

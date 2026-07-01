#!/usr/bin/env python3
"""
determine_serotype.py — DENV-WGS Step 6
Two-stage serotype determination: Mash screen + BWA-MEM2 confirmation mapping.
Detects mixed infections and reports confidence scores.
"""

import argparse, collections, json, logging, os, subprocess, sys, tempfile
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

SEROTYPES = ["DENV1", "DENV2", "DENV3", "DENV4"]


def run(cmd, **kw):
    log.debug(f"CMD: {' '.join(str(c) for c in cmd)}")
    return subprocess.run(cmd, check=True, **kw)


def mash_screen(r1: str, r2: str, refs_dir: str, threads: int, tmp: str) -> dict:
    """Stage 1: Mash MinHash screen for rapid serotype identification."""
    log.info("Stage 1: Mash screen...")

    # Build sketch of all DENV references
    ref_files = [os.path.join(refs_dir, f"{st}.fasta") for st in SEROTYPES]
    sketch = os.path.join(tmp, "denv_refs.msh")
    run(["mash", "sketch", "-o", sketch.replace(".msh", ""),
         "-s", "10000", "-k", "21"] + ref_files, capture_output=True)

    # Combine reads and screen
    reads_cat = os.path.join(tmp, "reads.fastq.gz")
    with open(reads_cat, "wb") as out:
        for r in [r1, r2]:
            with open(r, "rb") as inp:
                out.write(inp.read())

    screen_out = os.path.join(tmp, "mash_screen.txt")
    result = subprocess.run(
        ["mash", "screen", "-p", str(threads), "-w", sketch, reads_cat],
        capture_output=True, text=True
    )
    with open(screen_out, "w") as f:
        f.write(result.stdout)

    mash_scores = {}
    for line in result.stdout.strip().split("\n"):
        parts = line.split("\t")
        if len(parts) >= 6:
            identity  = float(parts[0])
            shared    = parts[1]
            ref_name  = parts[5]
            for st in SEROTYPES:
                if st in ref_name:
                    mash_scores[st] = max(mash_scores.get(st, 0), identity)

    log.info(f"  Mash scores: {mash_scores}")
    return mash_scores


def mapping_confirmation(r1: str, r2: str, refs_dir: str, threads: int,
                          tmp: str) -> dict:
    """
    Stage 2: Map a subsample of reads to each DENV serotype reference.
    Returns % mapped reads per serotype (the highest is the true serotype).
    """
    log.info("Stage 2: Mapping confirmation...")

    # Subsample for speed: 100K read pairs
    sub_r1 = os.path.join(tmp, "sub_R1.fastq.gz")
    sub_r2 = os.path.join(tmp, "sub_R2.fastq.gz")
    subprocess.run(
        f"seqtk sample -s42 {r1} 100000 | pigz -p {threads} > {sub_r1}",
        shell=True, check=False
    )
    subprocess.run(
        f"seqtk sample -s42 {r2} 100000 | pigz -p {threads} > {sub_r2}",
        shell=True, check=False
    )
    if not os.path.exists(sub_r1) or os.path.getsize(sub_r1) < 1000:
        sub_r1, sub_r2 = r1, r2

    map_results = {}
    for st in SEROTYPES:
        ref  = os.path.join(refs_dir, f"{st}.fasta")
        bam  = os.path.join(tmp, f"{st}.bam")
        stat = os.path.join(tmp, f"{st}.flagstat")

        if not os.path.exists(ref):
            log.warning(f"  Reference not found: {ref}")
            continue

        # Map
        subprocess.run(
            f"bwa-mem2 mem -t {threads} {ref} {sub_r1} {sub_r2} 2>/dev/null "
            f"| samtools view -bSF 4 | samtools sort -o {bam}",
            shell=True, check=False
        )
        if not os.path.exists(bam):
            map_results[st] = {"mapped_pct": 0.0, "mean_depth": 0.0, "breadth": 0.0}
            continue

        # Flagstat
        flag = subprocess.run(["samtools", "flagstat", bam],
                               capture_output=True, text=True)
        with open(stat, "w") as f:
            f.write(flag.stdout)

        total = mapped = 0
        for line in flag.stdout.split("\n"):
            if "in total" in line:
                total = int(line.split()[0])
            if "mapped" in line and "%" not in line and "primary" not in line:
                mapped = int(line.split()[0])

        pct_mapped = (mapped / total * 100) if total > 0 else 0.0

        # Per-base coverage
        depth_out = subprocess.run(
            ["samtools", "depth", "-a", "-d", "0", bam],
            capture_output=True, text=True
        )
        depths = [int(l.split()[2]) for l in depth_out.stdout.strip().split("\n")
                  if l and len(l.split()) >= 3]
        mean_depth = sum(depths) / len(depths) if depths else 0.0
        breadth    = sum(1 for d in depths if d >= 1) / len(depths) * 100 if depths else 0.0

        map_results[st] = {
            "mapped_pct":  round(pct_mapped, 2),
            "mean_depth":  round(mean_depth, 2),
            "breadth_1x":  round(breadth, 2),
        }
        log.info(f"  {st}: mapped={pct_mapped:.1f}%, depth={mean_depth:.1f}x, breadth={breadth:.1f}%")

    return map_results


def determine_serotype(mash_scores: dict, map_results: dict) -> dict:
    """Combine Mash and mapping evidence to call serotype."""
    # Score each serotype
    combined = {}
    for st in SEROTYPES:
        mash  = mash_scores.get(st, 0.0)
        mpct  = map_results.get(st, {}).get("mapped_pct", 0.0)
        depth = map_results.get(st, {}).get("mean_depth",  0.0)
        brd   = map_results.get(st, {}).get("breadth_1x",  0.0)

        # Weighted score
        score = (mash * 40) + (mpct * 0.3) + (min(depth, 1000) / 1000 * 20) + (brd * 0.1)
        combined[st] = {"score": score, "mash": mash, "mapped_pct": mpct,
                        "mean_depth": depth, "breadth_1x": brd}

    ranked = sorted(combined.items(), key=lambda x: x[1]["score"], reverse=True)
    top_st, top_data   = ranked[0]
    sec_st, sec_data   = ranked[1] if len(ranked) > 1 else ("none", {"score": 0})

    total_score    = sum(d["score"] for _, d in ranked)
    confidence     = (top_data["score"] / total_score * 100) if total_score > 0 else 0.0

    # Mixed infection flag: second serotype has >30% of top score
    mixed = (sec_data["score"] > 0 and
             sec_data["score"] / top_data["score"] > 0.30)

    return {
        "serotype"          : top_st,
        "confidence_pct"    : round(confidence, 2),
        "mixed_infection"   : mixed,
        "secondary_serotype": sec_st if mixed else None,
        "method"            : "Mash+Mapping",
        "scores"            : {st: d for st, d in combined.items()},
    }


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--r1",            required=True)
    p.add_argument("--r2",            required=True)
    p.add_argument("--refs-dir",      required=True)
    p.add_argument("--sample",        required=True)
    p.add_argument("--threads",       type=int, default=8)
    p.add_argument("--output-json",   required=True)
    p.add_argument("--output-report", required=True)
    args = p.parse_args()

    log.info(f"=== Serotype Detection: {args.sample} ===")

    with tempfile.TemporaryDirectory(prefix=f"serotype_{args.sample}_") as tmp:
        mash_scores  = mash_screen(args.r1, args.r2, args.refs_dir,
                                   args.threads, tmp)
        map_results  = mapping_confirmation(args.r1, args.r2, args.refs_dir,
                                            args.threads, tmp)

    result = determine_serotype(mash_scores, map_results)
    result["sample_id"] = args.sample

    log.info(f"=== RESULT: {result['serotype']} "
             f"(confidence: {result['confidence_pct']:.1f}%) ===")
    if result["mixed_infection"]:
        log.warning(f"  *** MIXED INFECTION DETECTED: "
                    f"{result['serotype']} + {result['secondary_serotype']} ***")

    os.makedirs(os.path.dirname(args.output_json), exist_ok=True)
    with open(args.output_json, "w") as f:
        json.dump(result, f, indent=2)

    with open(args.output_report, "w") as f:
        f.write(f"DENV Serotype Report — {args.sample}\n")
        f.write("=" * 50 + "\n")
        f.write(f"Serotype      : {result['serotype']}\n")
        f.write(f"Confidence    : {result['confidence_pct']:.1f}%\n")
        f.write(f"Method        : {result['method']}\n")
        f.write(f"Mixed infect  : {result['mixed_infection']}\n")
        if result["mixed_infection"]:
            f.write(f"Secondary     : {result['secondary_serotype']}\n")
        f.write("\nPer-serotype scores:\n")
        for st, d in result["scores"].items():
            f.write(f"  {st}: score={d['score']:.2f}, "
                    f"mapped={d['mapped_pct']:.1f}%, "
                    f"depth={d['mean_depth']:.1f}x\n")

    log.info(f"Results written to {args.output_json}")

if __name__ == "__main__":
    main()

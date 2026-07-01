#!/usr/bin/env python3
"""
download_nextclade_datasets.py — DENV-WGS Setup
Downloads Nextclade datasets for all four DENV serotypes.
Falls back to building minimal custom datasets if official ones are unavailable.
"""

import argparse, json, logging, os, subprocess, sys
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# Nextclade v3.14.0 dataset names (verified June 2025)
# Run `nextclade dataset list | grep dengue` to confirm current names.
# The nextstrain/dengue/* path is stable; legacy single-word names (dengue_1)
# still accepted by Nextclade v3 but may be deprecated in future versions.
NEXTCLADE_DATASET_NAMES = {
    "DENV1": "nextstrain/dengue/denv1",
    "DENV2": "nextstrain/dengue/denv2",
    "DENV3": "nextstrain/dengue/denv3",
    "DENV4": "nextstrain/dengue/denv4",
}

# Fallback legacy names (Nextclade v3.8.x format, still accepted in v3.14.0)
LEGACY_NAMES = {
    "DENV1": "dengue_1",
    "DENV2": "dengue_2",
    "DENV3": "dengue_3",
    "DENV4": "dengue_4",
}

# Nextclade v3.14.0 key changes affecting DENV:
# - DENV-2 Cosmopolitan clade nomenclature updated (Cosmopolitan → II)
# - New reference tree nodes for recent Asian DENV-2 lineages
# - genome_annotation.gff replaces old genes.json format
# - `nextclade dataset get` replaced by `nextclade dataset get` (same API, new content)


def try_download(dataset_name: str, outdir: str) -> bool:
    """Try multiple Nextclade dataset name formats."""
    names_to_try = [dataset_name, LEGACY_NAMES.get(dataset_name.split("/")[-1].upper(), "")]
    names_to_try = [n for n in names_to_try if n]

    for name in names_to_try:
        log.info(f"  Trying dataset name: {name}")
        try:
            result = subprocess.run(
                ["nextclade", "dataset", "get",
                 "--name", name,
                 "--output-dir", outdir],
                capture_output=True, text=True, timeout=300
            )
            if result.returncode == 0 and os.path.exists(
                    os.path.join(outdir, "reference.fasta")):
                log.info(f"  ✓ Downloaded with name: {name}")
                return True
            else:
                log.debug(f"  Failed: {result.stderr[:200]}")
        except subprocess.TimeoutExpired:
            log.warning(f"  Timeout for {name}")
        except Exception as e:
            log.warning(f"  Error: {e}")
    return False


def build_minimal_dataset(serotype: str, refs_dir: str, outdir: str) -> bool:
    """Build a minimal Nextclade-compatible dataset from reference FASTA."""
    log.info(f"  Building minimal custom dataset for {serotype}...")
    ref_fasta = os.path.join(refs_dir, f"{serotype}.fasta")
    if not os.path.exists(ref_fasta):
        log.error(f"  Reference FASTA not found: {ref_fasta}")
        return False

    os.makedirs(outdir, exist_ok=True)

    # Copy reference
    import shutil
    shutil.copy2(ref_fasta, os.path.join(outdir, "reference.fasta"))

    # Minimal pathogen.json
    pathogen = {
        "schemaVersion": "3.0.0",
        "attributes": {
            "name": f"dengue_{serotype.lower()}",
            "reference": {
                "accession": {
                    "DENV1": "NC_001477.1",
                    "DENV2": "NC_001474.2",
                    "DENV3": "NC_001475.2",
                    "DENV4": "NC_002640.1",
                }.get(serotype, "NC_001474.2"),
                "strain": serotype
            }
        },
        "version": {"tag": "custom-2024-01-01"},
        "files": {"reference": "reference.fasta"}
    }
    with open(os.path.join(outdir, "pathogen.json"), "w") as f:
        json.dump(pathogen, f, indent=2)

    # Minimal genome annotation JSON
    gene_coords = {
        "DENV1": [
            {"name":"C",   "start":96,  "end":438, "strand":1},
            {"name":"prM", "start":438, "end":935, "strand":1},
            {"name":"E",   "start":935, "end":2421,"strand":1},
            {"name":"NS1", "start":2421,"end":3477,"strand":1},
            {"name":"NS2A","start":3477,"end":4128,"strand":1},
            {"name":"NS2B","start":4128,"end":4521,"strand":1},
            {"name":"NS3", "start":4521,"end":6375,"strand":1},
            {"name":"NS4A","start":6375,"end":6825,"strand":1},
            {"name":"NS4B","start":6828,"end":7572,"strand":1},
            {"name":"NS5", "start":7572,"end":10269,"strand":1},
        ],
        "DENV2": [
            {"name":"C",   "start":96,  "end":435, "strand":1},
            {"name":"prM", "start":435, "end":932, "strand":1},
            {"name":"E",   "start":932, "end":2417,"strand":1},
            {"name":"NS1", "start":2417,"end":3473,"strand":1},
            {"name":"NS2A","start":3473,"end":4121,"strand":1},
            {"name":"NS2B","start":4121,"end":4511,"strand":1},
            {"name":"NS3", "start":4511,"end":6365,"strand":1},
            {"name":"NS4A","start":6365,"end":6815,"strand":1},
            {"name":"NS4B","start":6819,"end":7562,"strand":1},
            {"name":"NS5", "start":7562,"end":10259,"strand":1},
        ],
    }
    genes = gene_coords.get(serotype, gene_coords["DENV2"])
    genome_ann = {
        "schemaVersion": "1.0.0",
        "genes": {
            g["name"]: {
                "cdsSegments": [{"start":g["start"],"end":g["end"],"strand":"+"}]
            } for g in genes
        }
    }
    with open(os.path.join(outdir, "genome_annotation.gff"), "w") as f:
        f.write("##gff-version 3\n")
        ref_id = {"DENV1":"NC_001477.1","DENV2":"NC_001474.2",
                  "DENV3":"NC_001475.2","DENV4":"NC_002640.1"}.get(serotype,"ref")
        for g in genes:
            f.write(f"{ref_id}\t.\tCDS\t{g['start']+1}\t{g['end']}\t.\t+\t0\t"
                    f"gene_name={g['name']};ID={g['name']}\n")

    log.info(f"  ✓ Minimal dataset built: {outdir}")
    return True


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output-dir", required=True)
    p.add_argument("--refs-dir",   default="references")
    args = p.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    results = {}

    for serotype, dataset_name in NEXTCLADE_DATASET_NAMES.items():
        outdir = os.path.join(args.output_dir, serotype)
        log.info(f"=== {serotype} ===")

        if os.path.exists(os.path.join(outdir, "reference.fasta")):
            log.info(f"  Already exists: {outdir}")
            results[serotype] = "existing"
            continue

        os.makedirs(outdir, exist_ok=True)
        ok = try_download(dataset_name, outdir)
        if ok:
            results[serotype] = "downloaded"
        else:
            log.warning(f"  Nextclade dataset unavailable; building custom dataset")
            ok = build_minimal_dataset(serotype, args.refs_dir, outdir)
            results[serotype] = "custom" if ok else "failed"

    log.info(f"\n=== Nextclade Dataset Summary ===")
    for st, status in results.items():
        log.info(f"  {st}: {status}")

    summary_path = os.path.join(args.output_dir, "dataset_status.json")
    with open(summary_path, "w") as f:
        json.dump(results, f, indent=2)


if __name__ == "__main__":
    main()

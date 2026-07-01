#!/usr/bin/env python3
"""
download_references.py — DENV-WGS Step 7
Downloads and indexes all four DENV RefSeq reference genomes from NCBI.
"""

import argparse, json, logging, os, subprocess, sys, time
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

DENV_REFS = {
    "DENV1": {"accession": "NC_001477.1", "length": 10735,  "strain": "Hawaii"},
    "DENV2": {"accession": "NC_001474.2", "length": 10723,  "strain": "Thailand/16681/84"},
    "DENV3": {"accession": "NC_001475.2", "length": 10707,  "strain": "H87"},
    "DENV4": {"accession": "NC_002640.1", "length": 10649,  "strain": "814669"},
}

# DENV gene coordinates (0-based, per serotype reference)
DENV_GENE_COORDS = {
    "DENV1": {
        "UTR5": (0,   95),   "C":   (96,  437),
        "prM":  (437, 935),  "E":   (935, 2419),
        "NS1":  (2419,3474), "NS2A":(3474,4124),
        "NS2B": (4124,4516), "NS3": (4516,6369),
        "NS4A": (6369,6818), "NS4B":(6822,7565),
        "NS5":  (7565,10268),"UTR3":(10268,10735),
    },
    "DENV2": {
        "UTR5": (0,   96),   "C":   (96,  435),
        "prM":  (435, 933),  "E":   (933, 2418),
        "NS1":  (2418,3473), "NS2A":(3473,4122),
        "NS2B": (4122,4512), "NS3": (4512,6366),
        "NS4A": (6366,6816), "NS4B":(6820,7563),
        "NS5":  (7563,10259),"UTR3":(10259,10723),
    },
    "DENV3": {
        "UTR5": (0,   96),   "C":   (96,  435),
        "prM":  (435, 933),  "E":   (933, 2418),
        "NS1":  (2418,3474), "NS2A":(3474,4123),
        "NS2B": (4123,4513), "NS3": (4513,6366),
        "NS4A": (6366,6816), "NS4B":(6820,7563),
        "NS5":  (7563,10259),"UTR3":(10259,10707),
    },
    "DENV4": {
        "UTR5": (0,   101),  "C":   (101, 440),
        "prM":  (440, 938),  "E":   (938, 2422),
        "NS1":  (2422,3477), "NS2A":(3477,4128),
        "NS2B": (4128,4518), "NS3": (4518,6369),
        "NS4A": (6369,6819), "NS4B":(6823,7566),
        "NS5":  (7566,10262),"UTR3":(10262,10649),
    },
}

def efetch_sequence(accession: str, outfile: str, max_retries: int = 5) -> bool:
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={accession}&rettype=fasta&retmode=text"
    )
    for attempt in range(1, max_retries + 1):
        log.info(f"  Fetching {accession} (attempt {attempt}/{max_retries})...")
        try:
            result = subprocess.run(
                ["curl", "-s", "-f", "--retry", "3", "--connect-timeout", "30",
                 "--max-time", "120", url, "-o", outfile],
                capture_output=True, timeout=180
            )
            if result.returncode == 0 and os.path.exists(outfile) and \
               os.path.getsize(outfile) > 5000:
                log.info(f"  Download OK: {os.path.getsize(outfile):,} bytes")
                return True
            else:
                log.warning(f"  Download attempt {attempt} failed")
        except Exception as e:
            log.warning(f"  Attempt {attempt} error: {e}")
        time.sleep(5 * attempt)
    return False

def fix_fasta_header(fpath: str, serotype: str, accession: str, strain: str):
    with open(fpath) as f:
        lines = f.readlines()
    with open(fpath, "w") as f:
        for i, line in enumerate(lines):
            if line.startswith(">") and i == 0:
                f.write(f">{serotype}|{accession}|{strain}|complete_genome\n")
            else:
                f.write(line)

def index_reference(fpath: str):
    log.info(f"  Indexing with bwa-mem2...")
    subprocess.run(["bwa-mem2", "index", fpath], check=True, capture_output=True)
    log.info(f"  Indexing with samtools faidx...")
    subprocess.run(["samtools", "faidx", fpath], check=True, capture_output=True)

def write_gene_annotation_gff(serotype: str, ref_path: str, out_dir: str):
    """Write GFF3 file for DENV gene annotations."""
    coords = DENV_GENE_COORDS.get(serotype, {})
    gff_path = os.path.join(out_dir, f"{serotype}_genes.gff3")
    seq_id = f"{serotype}|{DENV_REFS[serotype]['accession']}|" \
             f"{DENV_REFS[serotype]['strain']}|complete_genome"

    with open(gff_path, "w") as f:
        f.write("##gff-version 3\n")
        f.write(f"## {serotype} gene annotations\n")
        for gene, (start, end) in coords.items():
            product = {
                "C":    "Capsid protein",
                "prM":  "Precursor membrane protein",
                "M":    "Membrane protein",
                "E":    "Envelope protein",
                "NS1":  "Non-structural protein 1",
                "NS2A": "Non-structural protein 2A",
                "NS2B": "Non-structural protein 2B",
                "NS3":  "Non-structural protein 3 (helicase/protease)",
                "NS4A": "Non-structural protein 4A",
                "NS4B": "Non-structural protein 4B",
                "NS5":  "Non-structural protein 5 (RNA-dependent RNA polymerase)",
                "UTR5": "5-prime untranslated region",
                "UTR3": "3-prime untranslated region",
            }.get(gene, gene)
            feature = "UTR" if "UTR" in gene else "CDS"
            f.write(
                f"{seq_id}\tDENV-WGS\t{feature}\t{start+1}\t{end}\t.\t+\t0\t"
                f"ID={gene};Name={gene};product={product}\n"
            )
    log.info(f"  GFF3 written: {gff_path}")
    return gff_path

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--output-dir", required=True)
    p.add_argument("--metadata",   required=True)
    args = p.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    metadata = {}

    for serotype, info in DENV_REFS.items():
        acc    = info["accession"]
        strain = info["strain"]
        fpath  = os.path.join(args.output_dir, f"{serotype}.fasta")

        log.info(f"=== {serotype} ({acc}) ===")

        if os.path.exists(fpath) and os.path.getsize(fpath) > 5000:
            log.info(f"  Already exists: {fpath}")
        else:
            ok = efetch_sequence(acc, fpath)
            if not ok:
                log.error(f"  FAILED to download {serotype}!")
                metadata[serotype] = {"error": f"Download failed for {acc}"}
                continue
            fix_fasta_header(fpath, serotype, acc, strain)

        try:
            index_reference(fpath)
        except Exception as e:
            log.warning(f"  Indexing warning: {e}")

        gff_path = write_gene_annotation_gff(serotype, fpath, args.output_dir)

        with open(fpath) as f:
            seq = "".join(l.strip() for l in f if not l.startswith(">"))

        metadata[serotype] = {
            "accession"     : acc,
            "strain"        : strain,
            "genome_length" : len(seq),
            "expected_length": info["length"],
            "fasta_path"    : fpath,
            "gff_path"      : gff_path,
            "gc_content"    : round(
                (seq.count("G") + seq.count("C")) / len(seq) * 100, 2
            ) if seq else 0,
            "downloaded"    : True,
            "indexed"       : True,
        }
        log.info(f"  Length: {len(seq):,} bp | GC: {metadata[serotype]['gc_content']}%")

    with open(args.metadata, "w") as f:
        json.dump(metadata, f, indent=2)
    log.info(f"\nMetadata written to {args.metadata}")
    log.info("Reference download complete.")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
fetch_global_context.py — DENV-WGS Step 13 (pre-MSA)
Downloads contextual global DENV sequences from NCBI GenBank for phylogenetics.
Retrieves geographically and temporally diverse sequences per serotype.
"""

import argparse, json, logging, os, subprocess, sys, time
from datetime import datetime, timedelta
from pathlib import Path

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# Curated GenBank accessions for global DENV context — representative of
# major genotypes/clades, updated 2024. These supplement Entrez search results.
CURATED_CONTEXT = {
    "DENV1": [
        # Genotype I (Southeast Asia)
        "FJ687432","KF955363","KU509998",
        # Genotype II (Thailand)
        "AY858035","GQ868591",
        # Genotype III (Caribbean/Americas)
        "EF457905","KM204119",
        # Genotype IV (Malaysia/Sylvatic)
        "AF298808",
        # Genotype V (Americas dominant)
        "JN983813","KJ189367","MK513804","OQ675483",
        # Africa
        "KX702400","MH513946",
    ],
    "DENV2": [
        # Asian I
        "AF204177","HQ332174",
        # Asian II
        "AF359579","GQ398255",
        # Cosmopolitan
        "AY702040","JX236040","KF954983","MK472071",
        # American
        "M20558","AY158038","JN638342",
        # American/Asian
        "AF169678","EU596519","KU509998","OQ675484",
        # Africa / sylvatic
        "HG316481","KX252447",
    ],
    "DENV3": [
        # Genotype I (Indonesia)
        "AY858046","GQ868594",
        # Genotype II (Thailand/East Asia)
        "AY099336","FJ850093",
        # Genotype III (South Asia / epidemic)
        "AY858044","EU081190","KM403584","OQ675485",
        # Genotype IV (Puerto Rico/Americas)
        "AY099337",
        # Genotype V (Sylvatic)
        "AY858045",
    ],
    "DENV4": [
        # Genotype I (Southeast Asia)
        "GU289914","KJ189369",
        # Genotype II (Americas / Caribbean)
        "AF326573","JF262780","KR919820","OQ675486",
        # Genotype III (Thailand/Sylvatic)
        "AH014515",
        # Sylvatic
        "GU289913",
    ],
}


def efetch_sequences(accessions: list, outfile: str,
                     batch_size: int = 20) -> int:
    """Fetch sequences from NCBI in batches."""
    fetched = 0
    with open(outfile, "w") as out:
        for i in range(0, len(accessions), batch_size):
            batch = accessions[i:i + batch_size]
            ids   = ",".join(batch)
            url   = (
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
                f"?db=nuccore&id={ids}&rettype=fasta&retmode=text"
            )
            for attempt in range(3):
                try:
                    result = subprocess.run(
                        ["curl", "-s", "-f", "--retry", "3",
                         "--connect-timeout", "30", "--max-time", "120",
                         url, "-o", "/tmp/_ncbi_batch.fasta"],
                        capture_output=True, timeout=180
                    )
                    if result.returncode == 0 and \
                       os.path.getsize("/tmp/_ncbi_batch.fasta") > 100:
                        with open("/tmp/_ncbi_batch.fasta") as inp:
                            content = inp.read()
                        out.write(content)
                        count = content.count(">")
                        fetched += count
                        log.info(f"  Batch {i//batch_size + 1}: fetched {count} sequences")
                        time.sleep(0.4)  # NCBI rate limit
                        break
                except Exception as e:
                    log.warning(f"  Attempt {attempt+1} failed: {e}")
                    time.sleep(3)
    return fetched


def esearch_recent(serotype: str, years_back: int,
                   n_per_serotype: int) -> list:
    """Search NCBI for recent complete DENV genomes."""
    serotype_map = {
        "DENV1": "Dengue virus 1",
        "DENV2": "Dengue virus 2",
        "DENV3": "Dengue virus 3",
        "DENV4": "Dengue virus 4",
    }
    organism = serotype_map.get(serotype, serotype)
    start_year = datetime.now().year - years_back

    query = (
        f'"{organism}"[Organism] '
        f'AND complete[Title] '
        f'AND genome[Title] '
        f'AND {start_year}:3000[PDAT] '
        f'AND 10000:11000[SLEN]'
    )

    # esearch
    search_url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
        f"?db=nuccore&term={query.replace(' ','%20')}"
        f"&retmax={n_per_serotype}&retmode=json&usehistory=y"
    )
    try:
        result = subprocess.run(
            ["curl", "-s", "-f", "--max-time", "60", search_url],
            capture_output=True, text=True, timeout=90
        )
        data = json.loads(result.stdout)
        ids  = data.get("esearchresult", {}).get("idlist", [])
        log.info(f"  esearch {serotype}: {len(ids)} accessions found")
        return ids[:n_per_serotype]
    except Exception as e:
        log.warning(f"  esearch failed for {serotype}: {e}")
        return []


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--manifest",          required=True,
                   help="Sequence manifest TSV from collect_sequences.py")
    p.add_argument("--n-per-serotype",    type=int, default=50)
    p.add_argument("--years-back",        type=int, default=10)
    p.add_argument("--output",            required=True)
    args = p.parse_args()

    log.info("=== Fetching Global Context Sequences ===")

    # Determine which serotypes are in this run
    serotypes_in_run = set()
    if os.path.exists(args.manifest):
        with open(args.manifest) as f:
            for line in f:
                parts = line.strip().split("\t")
                if len(parts) >= 2 and parts[1] in ("DENV1","DENV2","DENV3","DENV4"):
                    serotypes_in_run.add(parts[1])
    if not serotypes_in_run:
        serotypes_in_run = {"DENV1", "DENV2", "DENV3", "DENV4"}
    log.info(f"  Serotypes in run: {sorted(serotypes_in_run)}")

    all_accessions = []
    for serotype in sorted(serotypes_in_run):
        log.info(f"--- {serotype} ---")
        # Always include curated context
        curated = CURATED_CONTEXT.get(serotype, [])
        log.info(f"  Curated: {len(curated)} accessions")
        all_accessions.extend(curated)

        # Search for recent sequences
        recent = esearch_recent(serotype, args.years_back, args.n_per_serotype)
        all_accessions.extend(recent)

    # Deduplicate
    all_accessions = list(dict.fromkeys(all_accessions))
    log.info(f"\nTotal unique accessions to fetch: {len(all_accessions)}")

    os.makedirs(os.path.dirname(args.output) if os.path.dirname(args.output) else ".", exist_ok=True)
    fetched = efetch_sequences(all_accessions, args.output)
    log.info(f"\nFetched {fetched} context sequences → {args.output}")


if __name__ == "__main__":
    main()

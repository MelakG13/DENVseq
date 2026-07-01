#!/usr/bin/env python3
"""
annotate_variants.py — DENV-WGS Step 15
Annotates variants against DENV gene structure, predicts amino acid changes,
flags known resistance/virulence mutations, and generates per-sample reports.
"""

import argparse, csv, json, logging, os, sys
from pathlib import Path
from Bio import SeqIO
from Bio.Seq import Seq

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# ── DENV gene coordinates (1-based, inclusive) ────────────────────────────────
DENV_GENE_COORDS = {
    "DENV1": {
        "UTR5": (1, 96),    "C": (97, 438),      "prM": (439, 735),
        "E":  (936, 2421),  "NS1": (2422, 3477),  "NS2A": (3478, 4128),
        "NS2B":(4129, 4521),"NS3": (4522, 6375),  "NS4A": (6376, 6825),
        "NS4B":(6829, 7572),"NS5": (7573, 10269), "UTR3": (10270, 10735),
    },
    "DENV2": {
        "UTR5": (1, 96),    "C": (97, 435),       "prM": (436, 732),
        "E":  (934, 2418),  "NS1": (2419, 3474),  "NS2A": (3475, 4122),
        "NS2B":(4123, 4512),"NS3": (4513, 6366),  "NS4A": (6367, 6816),
        "NS4B":(6820, 7563),"NS5": (7564, 10259), "UTR3": (10260, 10723),
    },
    "DENV3": {
        "UTR5": (1, 96),    "C": (97, 435),       "prM": (436, 732),
        "E":  (934, 2418),  "NS1": (2419, 3474),  "NS2A": (3475, 4122),
        "NS2B":(4123, 4512),"NS3": (4513, 6366),  "NS4A": (6367, 6816),
        "NS4B":(6820, 7563),"NS5": (7564, 10259), "UTR3": (10260, 10707),
    },
    "DENV4": {
        "UTR5": (1, 101),   "C": (102, 440),      "prM": (441, 737),
        "E":  (939, 2422),  "NS1": (2423, 3477),  "NS2A": (3478, 4128),
        "NS2B":(4129, 4518),"NS3": (4519, 6369),  "NS4A": (6370, 6819),
        "NS4B":(6823, 7566),"NS5": (7567, 10262), "UTR3": (10263, 10649),
    },
}

# ── Known DENV mutations of clinical/epidemiological significance ─────────────
KNOWN_MUTATIONS = {
    # E protein — serotype, gene, aa_pos, ref_aa, alt_aa, significance
    ("DENV2", "E", 390, "N", "D"): "Increased replication fitness",
    ("DENV2", "E", 228, "K", "E"): "Epidemic lineage marker",
    ("DENV1", "E", 204, "R", "K"): "Virulence-associated",
    ("DENV3", "E", 345, "K", "R"): "Genotype III marker",
    # NS5 — RdRp mutations
    ("DENV2", "NS5", 372, "K", "R"): "Replication rate modulation",
    # NS1 — glycosylation sites
    ("DENV1", "NS1", 130, "N", "S"): "Loss of N-linked glycosylation",
    ("DENV2", "NS1", 130, "N", "S"): "Loss of N-linked glycosylation",
    # NS3 helicase
    ("DENV2", "NS3", 193, "R", "G"): "Helicase activity alteration",
    # prM
    ("DENV1", "prM", 17,  "G", "D"): "Increased immature virion secretion",
}

CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GGT':'G','GGC':'G','GGA':'G','GGG':'G',
}


def translate_codon(codon: str) -> str:
    return CODON_TABLE.get(codon.upper(), "?")


def get_gene_at_position(pos: int, serotype: str) -> tuple:
    """Return (gene_name, codon_position) for a given 1-based nucleotide position."""
    coords = DENV_GENE_COORDS.get(serotype, DENV_GENE_COORDS["DENV2"])
    for gene, (start, end) in coords.items():
        if start <= pos <= end:
            offset  = pos - start  # 0-based within gene
            codon_n = offset // 3 + 1
            codon_p = offset % 3
            return gene, codon_n, codon_p
    return "intergenic", 0, 0


def compute_aa_change(consensus_seq: str, pos: int, ref_nt: str, alt_nt: str,
                       serotype: str) -> dict:
    """Compute amino acid change for a given substitution."""
    gene, codon_n, codon_p = get_gene_at_position(pos, serotype)
    if gene in ("UTR5", "UTR3", "intergenic") or codon_n == 0:
        return {"gene": gene, "aa_pos": 0, "ref_aa": "-", "alt_aa": "-",
                "effect": "non-coding", "codon_n": 0}

    # Extract codon from consensus (0-based indexing)
    codon_start = pos - 1 - codon_p  # 0-based start of codon in genome
    if codon_start < 0 or codon_start + 3 > len(consensus_seq):
        return {"gene": gene, "aa_pos": codon_n, "ref_aa": "?", "alt_aa": "?",
                "effect": "unknown", "codon_n": codon_n}

    ref_codon = list(consensus_seq[codon_start:codon_start + 3])
    alt_codon = ref_codon.copy()
    alt_codon[codon_p] = alt_nt

    ref_aa = translate_codon("".join(ref_codon))
    alt_aa = translate_codon("".join(alt_codon))

    if ref_aa == alt_aa:
        effect = "synonymous"
    elif alt_aa == "*":
        effect = "stop_gained"
    elif ref_aa == "*":
        effect = "stop_lost"
    else:
        effect = "nonsynonymous"

    return {
        "gene":      gene,
        "aa_pos":    codon_n,
        "ref_aa":    ref_aa,
        "alt_aa":    alt_aa,
        "effect":    effect,
        "codon_n":   codon_n,
        "ref_codon": "".join(ref_codon),
        "alt_codon": "".join(alt_codon),
    }


def check_known_mutation(serotype: str, gene: str,
                          aa_pos: int, ref_aa: str, alt_aa: str) -> str:
    key = (serotype, gene, aa_pos, ref_aa, alt_aa)
    return KNOWN_MUTATIONS.get(key, "")


def parse_ivar_tsv(tsv_path: str) -> list:
    variants = []
    if not os.path.exists(tsv_path):
        return variants
    with open(tsv_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            try:
                dp   = int(row.get("TOTAL_DP", 0) or 0)
                af   = float(row.get("ALT_FREQ", 0) or 0)
                pval = float(row.get("PVAL", 1) or 1)
                if dp >= 10 and af >= 0.03:
                    variants.append({
                        "pos":     int(row.get("POS", 0)),
                        "ref":     row.get("REF", ""),
                        "alt":     row.get("ALT", ""),
                        "depth":   dp,
                        "alt_freq":af,
                        "ref_dp":  int(row.get("REF_DP", 0) or 0),
                        "alt_dp":  int(row.get("ALT_DP", 0) or 0),
                        "pval":    pval,
                        "pass":    dp >= 10 and af >= 0.03 and pval <= 0.05,
                    })
            except (ValueError, TypeError):
                continue
    return variants


def write_gff3(sample: str, serotype: str, annotations: list, outpath: str):
    """Write GFF3 annotation file."""
    coords = DENV_GENE_COORDS.get(serotype, DENV_GENE_COORDS["DENV2"])
    with open(outpath, "w") as f:
        f.write("##gff-version 3\n")
        f.write(f"## Sample: {sample} | Serotype: {serotype}\n")
        # Gene features
        for gene, (start, end) in coords.items():
            ftype = "UTR" if "UTR" in gene else "CDS"
            f.write(f"{sample}\tDENV-WGS\t{ftype}\t{start}\t{end}\t.\t+\t0\t"
                    f"ID={gene};Name={gene}\n")
        # Variant features
        for ann in annotations:
            f.write(
                f"{sample}\tDENV-WGS\tSNV\t{ann['pos']}\t{ann['pos']}\t.\t+\t.\t"
                f"ID=var_{ann['pos']};gene={ann.get('gene','?')};"
                f"effect={ann.get('effect','?')};"
                f"aa_change={ann.get('ref_aa','?')}{ann.get('aa_pos',0)}{ann.get('alt_aa','?')};"
                f"af={ann.get('alt_freq',0):.4f}\n"
            )


def write_html_annotation(sample: str, serotype: str,
                           annotations: list, outpath: str):
    """Write per-sample annotation HTML report."""
    rows = ""
    for ann in annotations:
        known = ann.get("known_mutation", "")
        known_badge = (f'<span style="background:#FFF3CD;color:#856404;'
                       f'padding:2px 8px;border-radius:10px;font-size:11px">'
                       f'⚠ {known}</span>') if known else ""
        eff_color = {
            "nonsynonymous": "#DC3545", "synonymous": "#28A745",
            "stop_gained": "#6F42C1", "non-coding": "#6C757D"
        }.get(ann.get("effect",""), "#6C757D")
        rows += (
            f"<tr>"
            f"<td>{ann.get('pos','')}</td>"
            f"<td>{ann.get('ref','')}</td>"
            f"<td>{ann.get('alt','')}</td>"
            f"<td><strong>{ann.get('gene','')}</strong></td>"
            f"<td>{ann.get('ref_aa','')}{ann.get('aa_pos','')}{ann.get('alt_aa','')}</td>"
            f"<td style='color:{eff_color};font-weight:600'>{ann.get('effect','')}</td>"
            f"<td>{ann.get('alt_freq',0):.3f}</td>"
            f"<td>{ann.get('depth','')}</td>"
            f"<td>{known_badge}</td>"
            f"</tr>\n"
        )
    html = f"""<!DOCTYPE html>
<html><head><meta charset="UTF-8">
<title>Variant Annotation — {sample}</title>
<style>
body{{font-family:Arial,sans-serif;padding:20px;font-size:13px}}
h2{{color:#1F3864}} table{{border-collapse:collapse;width:100%}}
th{{background:#1F3864;color:white;padding:8px 12px;text-align:left}}
td{{padding:7px 12px;border-bottom:1px solid #eee}}
tr:hover{{background:#f5f5f5}}
</style></head><body>
<h2>Variant Annotation — {sample} ({serotype})</h2>
<p>Total annotated variants: {len(annotations)}</p>
<table>
<tr><th>Position</th><th>Ref</th><th>Alt</th><th>Gene</th>
<th>AA Change</th><th>Effect</th><th>Alt Freq</th><th>Depth</th><th>Known Mutation</th></tr>
{rows}
</table></body></html>"""
    with open(outpath, "w") as f:
        f.write(html)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--vcf",            required=True)
    p.add_argument("--consensus",      required=True)
    p.add_argument("--serotype-json",  required=True)
    p.add_argument("--refs-dir",       required=True)
    p.add_argument("--sample",         required=True)
    p.add_argument("--output-tsv",     required=True)
    p.add_argument("--output-gff",     required=True)
    p.add_argument("--output-report",  required=True)
    args = p.parse_args()

    log.info(f"=== Variant Annotation: {args.sample} ===")

    with open(args.serotype_json) as f:
        st_data = json.load(f)
    serotype = st_data.get("serotype", "DENV2")
    log.info(f"  Serotype: {serotype}")

    # Load consensus sequence
    consensus_seq = ""
    if os.path.exists(args.consensus):
        for rec in SeqIO.parse(args.consensus, "fasta"):
            consensus_seq = str(rec.seq).upper()
            break
    log.info(f"  Consensus length: {len(consensus_seq):,} bp")

    # Load variants from TSV (iVar output is more reliable than VCF for this)
    tsv_path = args.vcf.replace(".vcf", "_variants.tsv")
    if not os.path.exists(tsv_path):
        tsv_path = args.vcf  # fallback
    variants = parse_ivar_tsv(tsv_path)
    log.info(f"  Variants loaded: {len(variants)}")

    # Annotate each variant
    annotations = []
    for var in variants:
        pos = var["pos"]
        ref = var["ref"]
        alt = var["alt"]

        # Only annotate SNPs for now (indels need frame-aware logic)
        if len(ref) == 1 and len(alt) == 1 and consensus_seq:
            aa_info = compute_aa_change(consensus_seq, pos, ref, alt, serotype)
        else:
            gene, _, _ = get_gene_at_position(pos, serotype)
            aa_info = {
                "gene": gene, "aa_pos": 0, "ref_aa": "-", "alt_aa": "-",
                "effect": "indel" if len(ref) != len(alt) else "complex",
                "codon_n": 0,
            }

        known = check_known_mutation(
            serotype, aa_info.get("gene",""),
            aa_info.get("aa_pos",0),
            aa_info.get("ref_aa",""),
            aa_info.get("alt_aa",""),
        )

        ann = {
            "sample_id":      args.sample,
            "serotype":       serotype,
            "pos":            pos,
            "ref":            ref,
            "alt":            alt,
            "depth":          var["depth"],
            "alt_freq":       round(var["alt_freq"], 4),
            "ref_depth":      var.get("ref_dp", 0),
            "alt_depth":      var.get("alt_dp", 0),
            "pval":           var.get("pval", 1),
            "gene":           aa_info.get("gene", "?"),
            "aa_pos":         aa_info.get("aa_pos", 0),
            "ref_aa":         aa_info.get("ref_aa", "-"),
            "alt_aa":         aa_info.get("alt_aa", "-"),
            "aa_change":      (f"{aa_info.get('ref_aa','')}"
                               f"{aa_info.get('aa_pos','')}"
                               f"{aa_info.get('alt_aa','')}"),
            "effect":         aa_info.get("effect", "unknown"),
            "ref_codon":      aa_info.get("ref_codon", ""),
            "alt_codon":      aa_info.get("alt_codon", ""),
            "known_mutation": known,
        }
        annotations.append(ann)

    log.info(f"  Annotated: {len(annotations)} variants")
    nonsynonymous = sum(1 for a in annotations if a["effect"] == "nonsynonymous")
    synonymous    = sum(1 for a in annotations if a["effect"] == "synonymous")
    known_count   = sum(1 for a in annotations if a["known_mutation"])
    log.info(f"  Nonsynonymous: {nonsynonymous}, Synonymous: {synonymous}, Known: {known_count}")

    # Write TSV
    os.makedirs(os.path.dirname(args.output_tsv), exist_ok=True)
    fields = [
        "sample_id","serotype","pos","ref","alt","depth","alt_freq",
        "ref_depth","alt_depth","pval","gene","aa_pos","ref_aa","alt_aa",
        "aa_change","effect","ref_codon","alt_codon","known_mutation"
    ]
    with open(args.output_tsv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(annotations)
    log.info(f"  TSV written: {args.output_tsv}")

    # Write GFF3
    write_gff3(args.sample, serotype, annotations, args.output_gff)
    log.info(f"  GFF3 written: {args.output_gff}")

    # Write HTML report
    write_html_annotation(args.sample, serotype, annotations, args.output_report)
    log.info(f"  HTML report: {args.output_report}")

    log.info("Annotation complete.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""
ivar_tsv_to_vcf.py — Convert iVar variant TSV to standard VCF format.
"""

import argparse, csv, datetime, json, logging, os, sys
from Bio import SeqIO

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)


def tsv_to_vcf(tsv_path, ref_fasta, sample_id, out_vcf):
    # Get reference sequence info
    ref_name   = "DENV_ref"
    ref_length = 10735
    if os.path.exists(ref_fasta):
        for rec in SeqIO.parse(ref_fasta, "fasta"):
            ref_name   = rec.id
            ref_length = len(rec.seq)
            break

    with open(out_vcf, "w") as vcf:
        vcf.write("##fileformat=VCFv4.2\n")
        vcf.write(f"##fileDate={datetime.date.today().strftime('%Y%m%d')}\n")
        vcf.write(f"##source=iVar v1.4.3\n")
        vcf.write(f"##reference={ref_fasta}\n")
        vcf.write(f"##contig=<ID={ref_name},length={ref_length}>\n")
        vcf.write('##INFO=<ID=DP,Number=1,Type=Integer,Description="Total depth">\n')
        vcf.write('##INFO=<ID=AF,Number=1,Type=Float,Description="Allele frequency">\n')
        vcf.write('##INFO=<ID=REF_DP,Number=1,Type=Integer,Description="Reference depth">\n')
        vcf.write('##INFO=<ID=ALT_DP,Number=1,Type=Integer,Description="Alternate depth">\n')
        vcf.write('##INFO=<ID=PVAL,Number=1,Type=Float,Description="Fisher exact test p-value">\n')
        vcf.write('##FILTER=<ID=PASS,Description="All filters passed">\n')
        vcf.write('##FILTER=<ID=LowDepth,Description="Total depth below threshold">\n')
        vcf.write('##FILTER=<ID=LowAF,Description="Allele frequency below threshold">\n')
        vcf.write('##FILTER=<ID=LowQual,Description="Low quality variant">\n')
        vcf.write(f'##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        vcf.write(f'##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        vcf.write(f'##FORMAT=<ID=AF,Number=1,Type=Float,Description="Allele frequency">\n')
        vcf.write(f'#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}\n')

        if not os.path.exists(tsv_path):
            log.warning(f"TSV not found: {tsv_path}")
            return

        with open(tsv_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                try:
                    pos    = int(row.get("POS",   0))
                    ref    = row.get("REF",   ".")
                    alt    = row.get("ALT",   ".")
                    dp     = int(float(row.get("TOTAL_DP",  0) or 0))
                    af     = float(row.get("ALT_FREQ",  0) or 0)
                    ref_dp = int(float(row.get("REF_DP",    0) or 0))
                    alt_dp = int(float(row.get("ALT_DP",    0) or 0))
                    pval   = float(row.get("PVAL",      1) or 1)

                    if pos == 0 or ref == "." or alt == ".":
                        continue

                    # Filter
                    filt = "PASS"
                    if dp < 10:
                        filt = "LowDepth"
                    elif af < 0.03:
                        filt = "LowAF"
                    elif pval > 0.05:
                        filt = "LowQual"

                    qual = min(60, int(-10 * (pval + 1e-300).__class__.__mro__[0].__module__ and
                                      __import__("math").log10(pval + 1e-300) * -1))

                    info  = f"DP={dp};AF={af:.6f};REF_DP={ref_dp};ALT_DP={alt_dp};PVAL={pval:.2e}"
                    gt    = "0/1" if af < 0.9 else "1/1"
                    fmt_v = f"{gt}:{dp}:{af:.4f}"

                    vcf.write(
                        f"{ref_name}\t{pos}\t.\t{ref}\t{alt}\t{qual:.0f}\t"
                        f"{filt}\t{info}\tGT:DP:AF\t{fmt_v}\n"
                    )
                except (ValueError, TypeError, ZeroDivisionError):
                    continue

    log.info(f"VCF written: {out_vcf}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--tsv",    required=True)
    p.add_argument("--ref",    required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--output", required=True)
    args = p.parse_args()
    os.makedirs(os.path.dirname(args.output) if os.path.dirname(args.output) else ".", exist_ok=True)
    tsv_to_vcf(args.tsv, args.ref, args.sample, args.output)


if __name__ == "__main__":
    main()

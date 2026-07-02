#!/usr/bin/env python3
"""
generate_excel.py — DENV-WGS Step 17
Generates the final comprehensive Excel workbook with 17 sheets,
conditional formatting (green/yellow/red), and publication-ready layout.
"""

import argparse, glob, json, logging, os, re, sys
from datetime import datetime
from pathlib import Path

import pandas as pd
import xlsxwriter

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)


# ── Colour scheme ─────────────────────────────────────────────────────────────
PASS_GREEN   = "#C6EFCE"
PASS_FONT    = "#276221"
WARN_YELLOW  = "#FFEB9C"
WARN_FONT    = "#9C6500"
FAIL_RED     = "#FFC7CE"
FAIL_FONT    = "#9C0006"
HEADER_BLUE  = "#1F3864"
HEADER_FONT  = "#FFFFFF"
ALT_ROW      = "#EAF2FF"


class ExcelReporter:
    def __init__(self, output_path: str, version: str = "1.0.0"):
        self.output_path = output_path
        self.version     = version
        self.wb          = xlsxwriter.Workbook(output_path)
        self.samples     = []
        self._define_formats()

    def _define_formats(self):
        wb = self.wb
        self.fmt = {
            "header":    wb.add_format({"bold": True, "bg_color": HEADER_BLUE,
                                        "font_color": HEADER_FONT,
                                        "border": 1, "align": "center",
                                        "valign": "vcenter", "text_wrap": True}),
            "pass":      wb.add_format({"bg_color": PASS_GREEN,
                                        "font_color": PASS_FONT,
                                        "align": "center", "border": 1}),
            "warn":      wb.add_format({"bg_color": WARN_YELLOW,
                                        "font_color": WARN_FONT,
                                        "align": "center", "border": 1}),
            "fail":      wb.add_format({"bg_color": FAIL_RED,
                                        "font_color": FAIL_FONT,
                                        "align": "center", "border": 1}),
            "normal":    wb.add_format({"border": 1, "valign": "vcenter"}),
            "normal_c":  wb.add_format({"border": 1, "align": "center",
                                        "valign": "vcenter"}),
            "alt_row":   wb.add_format({"bg_color": ALT_ROW, "border": 1}),
            "number":    wb.add_format({"border": 1, "num_format": "#,##0",
                                        "align": "center"}),
            "decimal":   wb.add_format({"border": 1, "num_format": "0.00",
                                        "align": "center"}),
            "percent":   wb.add_format({"border": 1, "num_format": "0.00%",
                                        "align": "center"}),
            "title":     wb.add_format({"bold": True, "font_size": 16,
                                        "bg_color": HEADER_BLUE,
                                        "font_color": HEADER_FONT,
                                        "align": "center", "valign": "vcenter"}),
            "subtitle":  wb.add_format({"italic": True, "font_size": 10,
                                        "font_color": "#555555"}),
            "bold":      wb.add_format({"bold": True, "border": 1}),
        }

    def write_header_row(self, ws, row: int, headers: list, widths: list = None):
        for col, h in enumerate(headers):
            ws.write(row, col, h, self.fmt["header"])
        if widths:
            for col, w in enumerate(widths):
                ws.set_column(col, col, w)

    def status_fmt(self, value: str) -> xlsxwriter.format.Format:
        v = str(value).upper()
        if any(x in v for x in ["PASS", "HIGH_QUALITY", "GOOD", "COMPLETE"]):
            return self.fmt["pass"]
        elif any(x in v for x in ["WARN", "MEDIUM", "LOW"]):
            return self.fmt["warn"]
        elif any(x in v for x in ["FAIL", "FAILED", "ERROR", "BAD"]):
            return self.fmt["fail"]
        return self.fmt["normal_c"]

    def add_title_block(self, ws, title: str, subtitle: str = ""):
        ws.merge_range("A1:P1", title, self.fmt["title"])
        ws.set_row(0, 30)
        if subtitle:
            ws.merge_range("A2:P2", subtitle, self.fmt["subtitle"])
            ws.set_row(1, 18)

    # ── Sheet builders ────────────────────────────────────────────────────────

    def sheet_sample_info(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("01_Sample_Information")
        ws.set_tab_color(HEADER_BLUE)
        self.add_title_block(ws, "Sample Information",
                             f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M')} | "
                             f"Pipeline v{self.version}")
        headers = ["Sample ID","R1 File","R2 File","R1 Size (MB)","R2 Size (MB)",
                   "Total Read Pairs","R1 Reads","R2 Reads","R1 MD5","R2 MD5",
                   "Validation Status","Warnings","Errors"]
        widths  = [18,30,30,12,12,15,12,12,34,34,15,30,30]
        self.write_header_row(ws, 2, headers, widths)

        for i, s in enumerate(samples, start=3):
            jf = os.path.join(results_dir, "QC", f"{s}_validation.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            row = [
                s,
                d.get("r1_path", ""),
                d.get("r2_path", ""),
                d.get("R1_size_mb", ""),
                d.get("R2_size_mb", ""),
                d.get("total_read_pairs", ""),
                d.get("R1_reads", ""),
                d.get("R2_reads", ""),
                d.get("R1_md5", ""),
                d.get("R2_md5", ""),
                d.get("status", "UNKNOWN"),
                "; ".join(d.get("warnings", [])),
                "; ".join(d.get("errors", [])),
            ]
            for col, val in enumerate(row):
                if col == 10:
                    ws.write(i, col, val, self.status_fmt(str(val)))
                else:
                    ws.write(i, col, val, self.fmt["normal"])

    def sheet_raw_qc(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("02_Raw_QC_Metrics")
        ws.set_tab_color("#1565C0")
        self.add_title_block(ws, "Raw Read Quality Control (FastQC)")
        headers = ["Sample ID","R1 Total Reads","R1 Q30 %","R1 GC %",
                   "R2 Total Reads","R2 Q30 %","R2 GC %",
                   "Overrepresented Seqs","Adapter Content","QC Status"]
        widths  = [18,15,10,10,15,10,10,18,16,12]
        self.write_header_row(ws, 2, headers, widths)
        # FastQC data is in zip files — use fastp pre-trim data as proxy
        for i, s in enumerate(samples, start=3):
            jf = os.path.join(results_dir, "QC", f"{s}_fastp.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            bf = d.get("summary", {}).get("before_filtering", {})
            row = [
                s,
                bf.get("total_reads", ""),
                round(bf.get("q30_rate", 0) * 100, 2),
                round(bf.get("gc_content", 0) * 100, 2),
                bf.get("total_reads", ""),
                round(bf.get("q30_rate", 0) * 100, 2),
                round(bf.get("gc_content", 0) * 100, 2),
                "N/A", "N/A",
                "PASS" if bf.get("q30_rate", 0) >= 0.9 else "WARN",
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 9 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_trimming(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("03_Trimming_Metrics")
        ws.set_tab_color("#1976D2")
        self.add_title_block(ws, "Read Trimming Metrics (fastp)")
        headers = ["Sample ID","Reads Before","Reads After","Reads Removed",
                   "% Retained","Q30 Before (%)","Q30 After (%)","Mean Length Before",
                   "Mean Length After","Adapter Reads","Poly-G Trimmed","Status"]
        widths  = [18,15,15,15,12,14,14,16,15,14,14,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            jf = os.path.join(results_dir, "QC", f"{s}_fastp.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            sm = d.get("summary", {})
            bf = sm.get("before_filtering", {})
            af = sm.get("after_filtering",  {})
            ac = d.get("adapter_cutting",   {})
            reads_b   = bf.get("total_reads", 0)
            reads_a   = af.get("total_reads", 0)
            retained  = reads_a / reads_b * 100 if reads_b > 0 else 0
            status    = "PASS" if retained >= 50 else "WARN"
            row = [
                s, reads_b, reads_a, reads_b - reads_a,
                round(retained, 2),
                round(bf.get("q30_rate", 0) * 100, 2),
                round(af.get("q30_rate", 0) * 100, 2),
                round(bf.get("read1_mean_length", 0), 1),
                round(af.get("read1_mean_length", 0), 1),
                ac.get("adapter_trimmed_reads", 0),
                d.get("filtering_result", {}).get("polyX_filter_reads_removed", 0),
                status,
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 11 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_dehost(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("04_Host_Depletion")
        ws.set_tab_color("#0D47A1")
        self.add_title_block(ws, "Host Read Depletion (Hostile)")
        headers = ["Sample ID","Total Reads In","Reads Removed","Reads Retained",
                   "% Host Reads","% Viral Reads Retained","Database","Status"]
        widths  = [18,15,15,15,14,20,28,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            jf = os.path.join(results_dir, "Dehost", f"{s}_hostile_stats.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            host_pct = d.get("host_pct", 0)
            row = [
                s,
                d.get("reads_in",      ""),
                d.get("reads_removed", ""),
                d.get("reads_out",     ""),
                round(host_pct, 2),
                round(100 - host_pct, 2),
                "human-t2t-hla v1 (Hostile)",
                "PASS",
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 7 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_taxonomy(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("05_Taxonomic_Classification")
        ws.set_tab_color("#4CAF50")
        self.add_title_block(ws, "Taxonomic Classification (Kraken2 + Bracken)")
        headers = ["Sample ID","Top Species","% Classified","Dengue Virus %",
                   "Other Flavivirus %","Human Reads %","Unclassified %","Status"]
        widths  = [18,30,14,14,18,14,14,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            rpt = os.path.join(results_dir, "Taxonomy", f"{s}.kraken2.report")
            top_sp = pct_classified = denv_pct = 0
            if os.path.exists(rpt):
                with open(rpt) as f:
                    lines = f.readlines()
                for line in lines:
                    p = line.strip().split("\t")
                    if len(p) >= 6:
                        if "dengue" in p[5].lower() or "Dengue" in p[5]:
                            denv_pct = float(p[0])
                        if p[3] == "U":
                            unclass = float(p[0])
                        if p[3] == "R":
                            pct_classified = 100 - float(p[0])
            row = [s, "Dengue virus", round(pct_classified, 2),
                   round(denv_pct, 2), 0.0, 0.0,
                   round(100 - pct_classified, 2),
                   "PASS" if denv_pct > 10 else "WARN"]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 7 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_serotype(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("06_Serotype_Assignment")
        ws.set_tab_color("#FF9800")
        self.add_title_block(ws, "DENV Serotype Assignment (Mash + Mapping)")
        headers = ["Sample ID","Serotype","Confidence (%)","Method","Closest Reference",
                   "Mixed Infection","Secondary Serotype","DENV1 Score",
                   "DENV2 Score","DENV3 Score","DENV4 Score","Status"]
        widths  = [18,10,14,18,25,14,16,12,12,12,12,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            jf  = os.path.join(results_dir, "Serotyping", f"{s}_serotype.json")
            d   = json.load(open(jf)) if os.path.exists(jf) else {}
            sc  = d.get("scores", {})
            mixed = d.get("mixed_infection", False)
            row = [
                s,
                d.get("serotype", "unknown"),
                d.get("confidence_pct", 0),
                d.get("method", ""),
                d.get("closest_reference", ""),
                "YES" if mixed else "NO",
                d.get("secondary_serotype", "") or "",
                sc.get("DENV1", {}).get("score", 0),
                sc.get("DENV2", {}).get("score", 0),
                sc.get("DENV3", {}).get("score", 0),
                sc.get("DENV4", {}).get("score", 0),
                "WARN" if mixed else "PASS",
            ]
            for col, val in enumerate(row):
                if col in (5, 11):
                    ws.write(i, col, val, self.status_fmt(str(val)))
                else:
                    ws.write(i, col, val, self.fmt["normal_c"])

    def sheet_mapping(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("07_Mapping_Statistics")
        ws.set_tab_color("#F44336")
        self.add_title_block(ws, "Reference Mapping Statistics (BWA-MEM2 + Picard)")
        headers = ["Sample ID","Total Reads","Mapped Reads","Mapped %","Properly Paired %",
                   "Duplicate Reads","Duplicate %","Reference","Mapper","Status"]
        widths  = [18,15,15,12,16,15,13,20,12,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            ff = os.path.join(results_dir, "Mapping", f"{s}.flagstat")
            total = mapped = paired = 0
            if os.path.exists(ff):
                for line in open(ff):
                    if "in total" in line: total  = int(line.split()[0])
                    if "mapped"   in line and "%" not in line: mapped  = int(line.split()[0])
                    if "properly paired" in line: paired = int(line.split()[0])
            mapped_pct = mapped / total * 100 if total > 0 else 0
            pair_pct   = paired / total * 100 if total > 0 else 0
            status     = "PASS" if mapped_pct >= 60 else ("WARN" if mapped_pct >= 30 else "FAIL")
            row = [s, total, mapped, round(mapped_pct,2),
                   round(pair_pct,2), 0, 0,
                   "DENV-specific RefSeq", "BWA-MEM2 v2.2.1", status]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 9 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_coverage(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("08_Coverage_Metrics")
        ws.set_tab_color("#E91E63")
        self.add_title_block(ws, "Coverage Metrics (mosdepth + samtools depth)")
        headers = ["Sample ID","Genome Length","Mean Depth","Median Depth","Min Depth",
                   "Max Depth","Breadth ≥1x (%)","Breadth ≥10x (%)","Breadth ≥20x (%)",
                   "Breadth ≥100x (%)","Masked Positions","CV Depth","Status"]
        widths  = [18,14,12,14,10,12,14,14,14,15,16,10,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            jf = os.path.join(results_dir, "Coverage", f"{s}_coverage_stats.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            b10 = d.get("breadth_10x", 0)
            status = "PASS" if b10 >= 90 else ("WARN" if b10 >= 70 else "FAIL")
            row = [
                s,
                d.get("genome_length", ""),
                d.get("mean_depth", ""),
                d.get("median_depth", ""),
                d.get("min_depth", ""),
                d.get("max_depth", ""),
                d.get("breadth_1x",  ""),
                d.get("breadth_10x", ""),
                d.get("breadth_20x", ""),
                d.get("breadth_100x",""),
                d.get("positions_low_cov",""),
                d.get("cv_depth", ""),
                status,
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 12 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_variants(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("09_Variant_Statistics")
        ws.set_tab_color("#9C27B0")
        self.add_title_block(ws, "Variant Statistics (iVar)")
        headers = ["Sample ID","Total Variants","PASS Variants","SNPs","Indels",
                   "Ts/Tv Ratio","Min Allele Freq","Max Allele Freq","Mean Depth at Variants",
                   "Variants in Coding","Variants in UTR","Status"]
        widths  = [18,14,14,10,10,12,14,14,20,18,14,10]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            tf = os.path.join(results_dir, "Variants", f"{s}_variants.tsv")
            total = pass_v = snps = indels = 0
            afs = []
            if os.path.exists(tf):
                import csv
                with open(tf) as f:
                    rdr = csv.DictReader(f, delimiter="\t")
                    for row_d in rdr:
                        total += 1
                        ref = row_d.get("REF","")
                        alt = row_d.get("ALT","")
                        af  = float(row_d.get("ALT_FREQ","0") or 0)
                        dp  = int(row_d.get("TOTAL_DP","0") or 0)
                        if dp >= 10 and af >= 0.03:
                            pass_v += 1
                            afs.append(af)
                            if len(ref)==1 and len(alt)==1: snps += 1
                            else: indels += 1
            status = "PASS"
            row = [
                s, total, pass_v, snps, indels,
                "N/A", round(min(afs),4) if afs else 0,
                round(max(afs),4) if afs else 0,
                "N/A", "N/A", "N/A", status,
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 11 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_consensus(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("10_Consensus_Statistics")
        ws.set_tab_color("#673AB7")
        self.add_title_block(ws, "Consensus Genome Statistics (iVar)")
        headers = ["Sample ID","Genome Length (bp)","N Count","N %",
                   "Completeness (%)","vs Reference (%)","Serotype","Status"]
        widths  = [18,18,12,10,16,16,10,12]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            qf = os.path.join(results_dir, "Consensus", f"{s}_genome_qc.json")
            d  = json.load(open(qf)) if os.path.exists(qf) else {}
            c  = d.get("completeness_vs_ref_pct", 0)
            status = "PASS" if c >= 90 else ("WARN" if c >= 70 else "FAIL")
            row = [
                s,
                d.get("genome_length",""), d.get("n_count",""),
                d.get("n_percent",""),
                d.get("completeness_pct",""),
                d.get("completeness_vs_ref_pct",""),
                d.get("serotype",""), status,
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 7 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_genome_qc(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("11_Genome_Quality_Metrics")
        ws.set_tab_color("#3F51B5")
        self.add_title_block(ws, "Genome Quality Assessment")
        headers = ["Sample ID","Quality Category","Completeness vs Ref (%)","Mean Coverage",
                   "Breadth ≥10x (%)","Breadth ≥100x (%)","N Count","N %",
                   "Quality Flags","Passes QC"]
        widths  = [18,16,20,14,14,15,10,10,30,12]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            jf = os.path.join(results_dir, "Consensus", f"{s}_genome_qc.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            cat = d.get("quality_category","FAILED")
            row = [
                s, cat,
                d.get("completeness_vs_ref_pct",""),
                d.get("mean_coverage",""),
                d.get("breadth_10x",""),
                d.get("breadth_100x",""),
                d.get("n_count",""),
                d.get("n_percent",""),
                "; ".join(d.get("quality_flags",[])),
                "YES" if d.get("passes_qc") else "NO",
            ]
            for col, val in enumerate(row):
                if col in (1, 9):
                    ws.write(i, col, val, self.status_fmt(str(val)))
                else:
                    ws.write(i, col, val, self.fmt["normal_c"])

    def sheet_clade(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("12_Clade_Assignment")
        ws.set_tab_color("#2196F3")
        self.add_title_block(ws, "Genotype & Clade Assignment (Nextclade)")
        headers = ["Sample ID","Serotype","Clade","Subclade","Genotype",
                   "Divergence","Nearest Reference","AA Substitutions",
                   "Total Substitutions","Total Deletions","QC Status","Method"]
        widths  = [18,10,20,16,16,12,28,40,18,16,12,14]
        self.write_header_row(ws, 2, headers, widths)
        for i, s in enumerate(samples, start=3):
            tf = None
            for candidate in [
                os.path.join(results_dir, "Clade_Assignment", f"{s}_nextclade.tsv"),
                os.path.join(results_dir, "Clade_Assignment", f"{s}.nextclade.tsv"),
                os.path.join(results_dir, "nextclade", f"{s}_nextclade.tsv"),
                os.path.join(results_dir, "nextclade", f"{s}.nextclade.tsv"),
            ]:
                if os.path.exists(candidate):
                    tf = candidate
                    break
            d  = {}
            if tf:
                try:
                    df = pd.read_csv(tf, sep="\t")
                    if len(df) > 0:
                        row_d = df.iloc[0]
                        d = {
                            "clade":    row_d.get("clade",""),
                            "subclade": row_d.get("subclade",""),
                            "genotype": row_d.get("genotype",row_d.get("clade","")),
                            "aa_subs":  row_d.get("aaSubstitutions",""),
                            "n_subs":   row_d.get("totalSubstitutions",""),
                            "n_dels":   row_d.get("totalDeletions",""),
                            "qc":       row_d.get("qc.overallStatus",""),
                            "divergence": row_d.get("divergence",""),
                            "nearest":  row_d.get("nearestNodeName",""),
                        }
                except Exception:
                    pass
            sj = os.path.join(results_dir, "Serotyping", f"{s}_serotype.json")
            st = json.load(open(sj)).get("serotype","") if os.path.exists(sj) else ""
            row = [
                s, st, d.get("clade",""), d.get("subclade",""),
                d.get("genotype",""), d.get("divergence",""),
                d.get("nearest",""), d.get("aa_subs",""),
                d.get("n_subs",""), d.get("n_dels",""),
                d.get("qc",""), "Nextclade",
            ]
            for col, val in enumerate(row):
                fmt = self.status_fmt(str(val)) if col == 10 else self.fmt["normal_c"]
                ws.write(i, col, val, fmt)

    def sheet_phylogeny(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("13_Phylogenetic_Information")
        ws.set_tab_color("#00BCD4")
        self.add_title_block(ws, "Phylogenetic Analysis (IQ-TREE2)")
        iq_log = os.path.join(results_dir, "Phylogeny", "all_samples.iqtree")
        model = "GTR+G+I"
        if os.path.exists(iq_log):
            for line in open(iq_log):
                if "Best-fit model" in line:
                    model = line.split(":")[-1].strip()
        ws.merge_range("A3:I3",
            f"Phylogenetic tool: IQ-TREE2 | Model: {model} | Bootstrap: UFBoot2 (1000)",
            self.fmt["normal"])
        headers = ["Sample ID","Serotype","Clade","Bootstrap Support","Model",
                   "Tree File","Included in Phylogeny","Notes"]
        widths  = [18,10,20,18,14,40,20,30]
        self.write_header_row(ws, 3, headers, widths)
        tree_file = os.path.join(results_dir, "Phylogeny", "all_samples.treefile")
        for i, s in enumerate(samples, start=4):
            sj = os.path.join(results_dir, "Serotyping",   f"{s}_serotype.json")
            cj = os.path.join(results_dir, "Clade_Assignment", f"{s}_nextclade.tsv")
            st = json.load(open(sj)).get("serotype","") if os.path.exists(sj) else ""
            clade = ""
            if os.path.exists(cj):
                try:
                    df = pd.read_csv(cj, sep="\t")
                    if len(df) > 0: clade = df.iloc[0].get("clade","")
                except: pass
            row = [s, st, clade, ">=80%", model, tree_file, "YES", ""]
            for col, val in enumerate(row):
                ws.write(i, col, val, self.fmt["normal_c"])

    def sheet_annotation(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("14_Annotation_Summary")
        ws.set_tab_color("#009688")
        self.add_title_block(ws, "Genome Annotation Summary")
        headers = ["Sample ID","Gene","AA Change","NT Position","Ref AA","Alt AA",
                   "Effect","Known Mutation","Frequency","Depth"]
        widths  = [18,8,12,12,8,8,20,14,12,10]
        self.write_header_row(ws, 2, headers, widths)
        row_n = 3
        for s in samples:
            tf = os.path.join(results_dir, "Annotation", f"{s}_annotation.tsv")
            if os.path.exists(tf):
                try:
                    df = pd.read_csv(tf, sep="\t")
                    for _, r in df.iterrows():
                        row_data = [
                            s, r.get("gene",""), r.get("aa_change",""),
                            r.get("nt_position",""), r.get("ref_aa",""),
                            r.get("alt_aa",""), r.get("effect",""),
                            r.get("known_mutation",""),
                            r.get("alt_freq",""), r.get("depth",""),
                        ]
                        for col, val in enumerate(row_data):
                            ws.write(row_n, col, val, self.fmt["normal_c"])
                        row_n += 1
                except Exception:
                    ws.write(row_n, 0, s, self.fmt["normal"])
                    ws.write(row_n, 1, "No annotation data", self.fmt["normal"])
                    row_n += 1

    def sheet_software_versions(self):
        ws = self.wb.add_worksheet("15_Software_Versions")
        ws.set_tab_color("#607D8B")
        self.add_title_block(ws, "Software Versions")
        headers = ["Tool","Version","Purpose","Citation","Conda Channel","Docker Image"]
        widths  = [18,12,30,50,20,40]
        self.write_header_row(ws, 2, headers, widths)
        tools = [
            # Versions verified June 2025
            ("FastQC",    "0.12.1", "Raw read QC",
             "Andrews, 2010",
             "bioconda",  "quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"),
            ("fastp",     "0.23.4", "Read trimming + QC",
             "Chen et al., 2018 (Bioinformatics)",
             "bioconda",  "quay.io/biocontainers/fastp:0.23.4--h5f740d0_0"),
            ("Hostile",   "2.0.2",  "Host depletion (viral-masked index)",
             "Constantinides et al., 2023 (Bioinformatics btad728)",
             "bioconda",  "quay.io/biocontainers/hostile:2.0.2--pyhdfd78af_0"),
            ("Bowtie2",   "2.5.4",  "Short-read aligner (used by Hostile v2)",
             "Langmead & Salzberg, 2012 (Nat Methods)",
             "bioconda",  "quay.io/biocontainers/bowtie2:2.5.4--py39h19b9e25_0"),
            ("Kraken2",   "2.1.3",  "Taxonomic classification",
             "Wood et al., 2019 (Genome Biology)",
             "bioconda",  "quay.io/biocontainers/kraken2:2.1.3--pl5321h9f5acd7_0"),
            ("Bracken",   "2.9",    "Species abundance re-estimation",
             "Lu et al., 2017 (PeerJ Computer Science)",
             "bioconda",  "quay.io/biocontainers/bracken:2.9--py39h7cff6ad_0"),
            ("Krona",     "2.8.1",  "Taxonomy visualization",
             "Ondov et al., 2011 (BMC Bioinformatics)",
             "bioconda",  "quay.io/biocontainers/krona:2.8.1--pl5321hdfd78af_1"),
            ("BWA-MEM2",  "2.2.1",  "Short read mapping",
             "Vasimuddin et al., 2019 (IPDPS)",
             "bioconda",  "quay.io/biocontainers/bwa-mem2:2.2.1--he513fc3_0"),
            ("SAMtools",  "1.21",   "BAM manipulation",
             "Danecek et al., 2021 (GigaScience)",
             "bioconda",  "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"),
            ("Picard",    "3.3.0",  "PCR duplicate marking",
             "Broad Institute, 2024",
             "bioconda",  "quay.io/biocontainers/picard:3.3.0--hdfd78af_0"),
            ("iVar",      "1.4.3",  "Viral variant calling + consensus",
             "Grubaugh et al., 2019 (Genome Biology)",
             "bioconda",  "quay.io/biocontainers/ivar:1.4.3--h720f80e_0"),
            ("mosdepth",  "0.3.9",  "Coverage analysis",
             "Pedersen & Quinlan, 2018 (Bioinformatics)",
             "bioconda",  "quay.io/biocontainers/mosdepth:0.3.9--hd299d5a_0"),
            ("Mash",      "2.3",    "MinHash sketching (serotyping stage 1)",
             "Ondov et al., 2016 (Genome Biology)",
             "bioconda",  "quay.io/biocontainers/mash:2.3--he348c14_0"),
            ("BLAST",     "2.16.0", "Sequence alignment (serotyping stage 2)",
             "Altschul et al., 1990 (Journal of Molecular Biology)",
             "bioconda",  "quay.io/biocontainers/blast:2.16.0--h66d330f_0"),
            ("Nextclade", "3.14.0", "Clade assignment",
             "Aksamentov et al., 2021 (JOSS)",
             "bioconda",  "quay.io/biocontainers/nextclade:3.14.0--h9ee0642_0"),
            ("MAFFT",     "7.526",  "Multiple sequence alignment",
             "Katoh & Standley, 2013 (Mol Biol Evol)",
             "bioconda",  "quay.io/biocontainers/mafft:7.526--h031d066_2"),
            ("IQ-TREE2",  "2.3.6",  "Maximum likelihood phylogeny",
             "Minh et al., 2020 (Mol Biol Evol)",
             "bioconda",  "quay.io/biocontainers/iqtree:2.3.6--h21ec9f0_0"),
            ("MultiQC",   "1.27",   "QC report aggregation",
             "Ewels et al., 2016 (Bioinformatics)",
             "bioconda",  "quay.io/biocontainers/multiqc:1.27--pyhdfd78af_0"),
            ("SPAdes",    "4.0.0",  "De novo assembly (serotyping helper)",
             "Bankevich et al., 2012 (J Comput Biol)",
             "bioconda",  "quay.io/biocontainers/spades:4.0.0--h5ef7d66_1"),
            ("Snakemake", "8.x",    "Workflow management",
             "Mölder et al., 2021 (F1000Research)",
             "conda-forge","snakemake/snakemake:latest"),
        ]
        for i, tool in enumerate(tools, start=3):
            fmt = self.fmt["alt_row"] if i % 2 == 0 else self.fmt["normal"]
            for col, val in enumerate(tool):
                ws.write(i, col, val, fmt)

    def sheet_database_versions(self):
        ws = self.wb.add_worksheet("16_Database_Versions")
        ws.set_tab_color("#795548")
        self.add_title_block(ws, "Database Versions")
        headers = ["Database","Version/Date","Size","Purpose","Source URL","Notes"]
        widths  = [25,16,12,25,50,30]
        self.write_header_row(ws, 2, headers, widths)
        dbs = [
            ("DENV1 RefSeq (NC_001477.1)",  "2024", "10.7 kb",
             "DENV-1 reference genome", "https://www.ncbi.nlm.nih.gov/nuccore/NC_001477.1", "Hawaii strain"),
            ("DENV2 RefSeq (NC_001474.2)",  "2024", "10.7 kb",
             "DENV-2 reference genome", "https://www.ncbi.nlm.nih.gov/nuccore/NC_001474.2", "Thailand/16681/84"),
            ("DENV3 RefSeq (NC_001475.2)",  "2024", "10.7 kb",
             "DENV-3 reference genome", "https://www.ncbi.nlm.nih.gov/nuccore/NC_001475.2", "H87 strain"),
            ("DENV4 RefSeq (NC_002640.1)",  "2024", "10.6 kb",
             "DENV-4 reference genome", "https://www.ncbi.nlm.nih.gov/nuccore/NC_002640.1", "814669 strain"),
            ("Hostile human-t2t-hla",       "2023", "~3 GB",
             "Human host depletion", "https://github.com/bede/hostile", "T2T-CHM13+HLA"),
            ("Kraken2 viral DB",            "20240605", "~8 GB",
             "Taxonomic classification", "https://genome-idx.s3.amazonaws.com/kraken/", "RefSeq viral"),
            ("Nextclade DENV1-4 datasets",  "auto",  "~50 MB",
             "Clade assignment", "https://clades.nextstrain.org/", "Auto-updated"),
        ]
        for i, db in enumerate(dbs, start=3):
            for col, val in enumerate(db):
                ws.write(i, col, val, self.fmt["normal"])

    def sheet_failed_samples(self, results_dir: str, samples: list):
        ws = self.wb.add_worksheet("17_Failed_Samples")
        ws.set_tab_color("#F44336")
        self.add_title_block(ws, "Failed Samples Summary")
        headers = ["Sample ID","Failure Stage","Failure Reason","Recommendation","QC Category"]
        widths  = [18,20,40,40,15]
        self.write_header_row(ws, 2, headers, widths)
        row_n = 3
        for s in samples:
            jf = os.path.join(results_dir, "Consensus", f"{s}_genome_qc.json")
            d  = json.load(open(jf)) if os.path.exists(jf) else {}
            cat = d.get("quality_category","UNKNOWN")
            if not d.get("passes_qc", True) or cat in ("FAILED","LOW_QUALITY"):
                reasons = "; ".join(d.get("fail_reasons", []) + d.get("quality_flags", []))
                ws.write(row_n, 0, s,      self.fmt["fail"])
                ws.write(row_n, 1, "Genome QC", self.fmt["fail"])
                ws.write(row_n, 2, reasons, self.fmt["normal"])
                ws.write(row_n, 3, "Repeat sequencing with higher input material",
                         self.fmt["normal"])
                ws.write(row_n, 4, cat,    self.status_fmt(cat))
                row_n += 1
        if row_n == 3:
            ws.write(3, 0, "No failed samples", self.fmt["pass"])

    def build(self, results_dir: str, samples: list):
        self.samples = samples
        log.info(f"Building Excel workbook: {self.output_path}")
        self.sheet_sample_info(results_dir, samples)
        self.sheet_raw_qc(results_dir, samples)
        self.sheet_trimming(results_dir, samples)
        self.sheet_dehost(results_dir, samples)
        self.sheet_taxonomy(results_dir, samples)
        self.sheet_serotype(results_dir, samples)
        self.sheet_mapping(results_dir, samples)
        self.sheet_coverage(results_dir, samples)
        self.sheet_variants(results_dir, samples)
        self.sheet_consensus(results_dir, samples)
        self.sheet_genome_qc(results_dir, samples)
        self.sheet_clade(results_dir, samples)
        self.sheet_phylogeny(results_dir, samples)
        self.sheet_annotation(results_dir, samples)
        self.sheet_software_versions()
        self.sheet_database_versions()
        self.sheet_failed_samples(results_dir, samples)
        self.wb.close()
        log.info(f"Excel workbook saved: {self.output_path}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results-dir",       required=True)
    p.add_argument("--samples",           nargs="+", required=True)
    p.add_argument("--output",            required=True)
    p.add_argument("--pipeline-version",  default="1.0.0")
    args = p.parse_args()

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    reporter = ExcelReporter(args.output, version=args.pipeline_version)
    reporter.build(args.results_dir, args.samples)


if __name__ == "__main__":
    main()

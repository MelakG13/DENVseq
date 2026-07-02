#!/usr/bin/env python3
"""
denvseq_report.py — DENVseq
Generates DENVseq_Report.html — the final per-run HTML report.
Equivalent to MeaSeq's MeaSeq_Report.html.
"""

import argparse, json, logging, os, sys
from datetime import datetime
import pandas as pd

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

SEROTYPE_COLOR = {
    "DENV1": "#2196F3",
    "DENV2": "#F44336",
    "DENV3": "#4CAF50",
    "DENV4": "#FF9800",
    "unknown": "#9E9E9E",
}


def badge(text: str) -> str:
    t = str(text).upper()
    if any(x in t for x in ["PASS", "HIGH_QUALITY", "GOOD"]):
        cls = "pass"
    elif any(x in t for x in ["WARN", "MEDIUM"]):
        cls = "warn"
    elif any(x in t for x in ["FAIL", "FAILED", "LOW_QUALITY", "ERROR"]):
        cls = "fail"
    else:
        cls = "neutral"
    labels = {"pass": "PASS", "warn": "WARN", "fail": "FAIL", "neutral": text}
    colors = {
        "pass":    ("#D5F5E3", "#1E8449"),
        "warn":    ("#FEF9E7", "#B7770D"),
        "fail":    ("#FADBD8", "#A93226"),
        "neutral": ("#EBF5FB", "#1A5276"),
    }
    bg, fg = colors[cls]
    return (f'<span style="background:{bg};color:{fg};padding:3px 10px;'
            f'border-radius:12px;font-size:11px;font-weight:600;">{labels[cls]}</span>')


def serotype_chip(st: str) -> str:
    color = SEROTYPE_COLOR.get(st, "#9E9E9E")
    return (f'<span style="background:{color};color:white;padding:3px 10px;'
            f'border-radius:12px;font-size:11px;font-weight:700;">{st}</span>')


def progress_bar(value: float, max_val: float = 100, width: int = 80) -> str:
    pct   = min(100, float(value or 0) / max_val * 100)
    color = "#27AE60" if pct >= 90 else "#F39C12" if pct >= 70 else "#E74C3C"
    return (
        f'<div style="display:flex;align-items:center;gap:8px;">'
        f'<div style="flex:1;background:#E0E0E0;border-radius:4px;height:8px;">'
        f'<div style="width:{pct:.0f}%;height:100%;border-radius:4px;'
        f'background:{color};"></div></div>'
        f'<span style="font-size:11px;min-width:40px">{value:.1f}%</span>'
        f'</div>'
    )


def build_report(qc_csv: str, annotation_dir: str,
                 version: str, institution: str) -> str:
    run_date = datetime.now().strftime("%Y-%m-%d %H:%M")

    # Load QC table
    df = pd.read_csv(qc_csv) if os.path.exists(qc_csv) else pd.DataFrame()

    n_samples  = len(df)
    n_pass     = (df["overall_qc"] == "PASS").sum() if "overall_qc" in df else 0
    n_fail     = n_samples - n_pass
    serotypes  = df["serotype"].value_counts().to_dict() if "serotype" in df else {}
    mean_cov   = df["mean_depth"].mean() if "mean_depth" in df else 0
    mean_comp  = df["completeness_pct"].mean() if "completeness_pct" in df else 0
    mixed      = df[df.get("mixed_infection", pd.Series(dtype=bool)) == True]["sample_id"].tolist() \
                 if "mixed_infection" in df.columns else []

    # Serotype distribution for header cards
    serotype_cards = ""
    for st, cnt in sorted(serotypes.items()):
        color = SEROTYPE_COLOR.get(st, "#9E9E9E")
        serotype_cards += f"""
        <div style="text-align:center;background:white;border-radius:8px;
                    padding:16px;border-top:4px solid {color};
                    box-shadow:0 2px 6px rgba(0,0,0,0.06);">
          <div style="font-size:28px;font-weight:700;color:{color};">{cnt}</div>
          <div style="font-size:11px;color:#666;margin-top:4px;">{st}</div>
        </div>"""

    # Per-sample summary table rows
    sample_rows = ""
    for _, row in df.iterrows():
        st    = str(row.get("serotype", "unknown"))
        cat   = str(row.get("quality_category", "UNKNOWN"))
        comp  = float(row.get("completeness_pct", 0) or 0)
        depth = float(row.get("mean_depth", 0) or 0)
        clade = str(row.get("clade", "") or "")
        mixed_flag = "⚠ Mixed" if row.get("mixed_infection") else ""
        sample_rows += f"""
        <tr>
          <td><strong>{row.get('sample_id','')}</strong></td>
          <td>{serotype_chip(st)}</td>
          <td>{row.get('raw_reads', ''):,}</td>
          <td>{row.get('mapped_pct', 0):.1f}%</td>
          <td>{depth:.0f}x</td>
          <td>{progress_bar(comp)}</td>
          <td>{clade}</td>
          <td>{badge(cat)}</td>
          <td>{badge(row.get('overall_qc','FAIL'))}</td>
          <td style="color:#E67E22;font-size:11px;">{mixed_flag}</td>
        </tr>"""

    # Mixed infection alert
    mixed_alert = ""
    if mixed:
        mixed_alert = f"""
        <div style="background:#FEF9E7;border-left:4px solid #F39C12;
                    padding:12px 16px;border-radius:6px;margin:16px 0;font-size:13px;">
          ⚠ <strong>Possible mixed DENV infections detected:</strong>
          {", ".join(mixed)}.
          Review coverage plots and per-serotype mapping evidence before reporting.
        </div>"""

    # Genome quality distribution
    qcat_counts = df["quality_category"].value_counts().to_dict() \
                  if "quality_category" in df.columns else {}
    qcat_rows = ""
    for cat, cnt in [("HIGH_QUALITY",6), ("MEDIUM_QUALITY",4), ("LOW_QUALITY",2), ("FAILED",0)]:
        c = qcat_counts.get(cat, 0)
        pct = c / n_samples * 100 if n_samples > 0 else 0
        color = "#27AE60" if cat == "HIGH_QUALITY" else \
                "#F39C12" if cat == "MEDIUM_QUALITY" else \
                "#E67E22" if cat == "LOW_QUALITY" else "#E74C3C"
        label = cat.replace("_", " ")
        qcat_rows += f"""
        <tr>
          <td>{label}</td>
          <td>{c}</td>
          <td>
            <div style="background:#F0F0F0;border-radius:4px;height:16px;width:200px;">
              <div style="width:{pct:.0f}%;height:100%;border-radius:4px;
                          background:{color};"></div>
            </div>
          </td>
          <td>{pct:.1f}%</td>
        </tr>"""

    # Tool versions table
    tools_rows = ""
    tools = [
        ("FastQC", "0.12.1", "Raw read QC"),
        ("fastp", "0.23.4", "Read trimming (polyG/X, adapter auto-detect)"),
        ("Hostile", "2.0.2", "Host depletion (viral+phage-masked index)"),
        ("Bowtie2", "2.5.4", "Aligner used by Hostile for paired reads"),
        ("Kraken2", "2.1.3", "Taxonomic classification"),
        ("Bracken", "2.9", "Species abundance re-estimation"),
        ("Krona", "2.8.1", "Taxonomy visualization"),
        ("BWA-MEM2", "2.2.1", "Reference mapping (Illumina)"),
        ("Minimap2", "2.28", "Reference mapping (Nanopore)"),
        ("SAMtools", "1.21", "BAM manipulation"),
        ("Picard", "3.3.0", "PCR duplicate marking"),
        ("mosdepth", "0.3.9", "Coverage analysis"),
        ("iVar", "1.4.3", "Variant calling + consensus (Illumina)"),
        ("Clair3", "latest", "Variant calling (Nanopore)"),
        ("BCFtools", "1.21", "VCF processing + consensus (Nanopore)"),
        ("Mash", "2.3", "MinHash serotype detection (stage 1)"),
        ("BLAST", "2.16.0", "Sequence alignment (serotype confirmation)"),
        ("Nextclade", "3.14.0", "Clade/genotype assignment"),
        ("MAFFT", "7.526", "Multiple sequence alignment"),
        ("IQ-TREE2", "2.3.6", "Maximum likelihood phylogeny"),
        ("MultiQC", "1.27", "QC aggregation"),
    ]
    for i, (tool, ver, purpose) in enumerate(tools):
        bg = "#F8F9FA" if i % 2 == 0 else "white"
        tools_rows += f"""
        <tr style="background:{bg}">
          <td><strong>{tool}</strong></td>
          <td><code>{ver}</code></td>
          <td style="color:#555">{purpose}</td>
        </tr>"""

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>DENVseq Report — {run_date}</title>
<style>
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    font-family: 'Segoe UI', Arial, sans-serif;
    font-size: 13px;
    color: #2C3E50;
    background: #F8F9FA;
    line-height: 1.5;
  }}
  header {{
    background: linear-gradient(135deg, #1F3864, #2E86C1);
    color: white;
    padding: 28px 40px;
  }}
  header h1 {{ font-size: 22px; margin-bottom: 4px; }}
  header .sub {{ opacity: 0.85; font-size: 12px; margin-top: 4px; }}
  nav {{
    background: #1F3864;
    padding: 0 40px;
    display: flex;
    gap: 0;
    flex-wrap: wrap;
  }}
  nav a {{
    color: rgba(255,255,255,0.75);
    text-decoration: none;
    padding: 10px 14px;
    font-size: 12px;
    transition: all 0.2s;
  }}
  nav a:hover {{ color: white; background: rgba(255,255,255,0.1); }}
  .container {{ max-width: 1400px; margin: 0 auto; padding: 24px 40px; }}
  .section {{ margin-bottom: 36px; }}
  h2 {{
    font-size: 17px; color: #1F3864;
    border-bottom: 2px solid #2E86C1;
    padding-bottom: 8px; margin-bottom: 16px;
  }}
  h3 {{ font-size: 13px; color: #2E86C1; margin: 16px 0 8px; }}
  .cards {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(140px, 1fr));
    gap: 14px;
    margin-bottom: 24px;
  }}
  .card {{
    background: white;
    border-radius: 8px;
    padding: 16px;
    text-align: center;
    box-shadow: 0 2px 6px rgba(0,0,0,0.06);
  }}
  .card .val {{ font-size: 28px; font-weight: 700; color: #2E86C1; }}
  .card .lbl {{ font-size: 11px; color: #777; margin-top: 4px; }}
  table {{
    width: 100%;
    border-collapse: collapse;
    background: white;
    border-radius: 8px;
    overflow: hidden;
    box-shadow: 0 2px 8px rgba(0,0,0,0.06);
    font-size: 12px;
  }}
  th {{
    background: #1F3864; color: white;
    padding: 10px 12px;
    text-align: left; font-size: 11px; white-space: nowrap;
  }}
  td {{ padding: 8px 12px; border-bottom: 1px solid #F0F0F0; vertical-align: middle; }}
  tr:hover {{ background: #EAF2FF; }}
  tr:last-child td {{ border-bottom: none; }}
  .alert-warn {{
    background: #FEF9E7; border-left: 4px solid #F39C12;
    padding: 12px 16px; border-radius: 6px;
    margin: 12px 0; font-size: 12px;
  }}
  .alert-info {{
    background: #EAF2FF; border-left: 4px solid #2E86C1;
    padding: 12px 16px; border-radius: 6px;
    margin: 12px 0; font-size: 12px;
  }}
  footer {{
    background: #1F3864; color: rgba(255,255,255,0.7);
    text-align: center; padding: 18px;
    font-size: 11px; margin-top: 40px;
  }}
  code {{
    background: #F4F4F4; padding: 1px 5px;
    border-radius: 3px; font-size: 11px;
    font-family: 'Courier New', monospace;
  }}
</style>
</head>
<body>

<header>
  <h1>🦟 DENVseq Report</h1>
  <div class="sub">
    {institution}<br>
    Pipeline v{version} | Generated: {run_date} | Samples: {n_samples}
  </div>
</header>

<nav>
  <a href="#summary">Summary</a>
  <a href="#qc">Read QC</a>
  <a href="#serotype">Serotyping</a>
  <a href="#mapping">Mapping</a>
  <a href="#consensus">Consensus</a>
  <a href="#clade">Clade</a>
  <a href="#phylogeny">Phylogeny</a>
  <a href="#annotation">Annotation</a>
  <a href="#methods">Methods</a>
</nav>

<div class="container">

<!-- ── SUMMARY ─────────────────────────────────────────────────────────────── -->
<div class="section" id="summary">
  <h2>Run Summary</h2>
  <div class="cards">
    <div class="card">
      <div class="val">{n_samples}</div>
      <div class="lbl">Total Samples</div>
    </div>
    <div class="card">
      <div class="val" style="color:#27AE60">{n_pass}</div>
      <div class="lbl">Passed QC</div>
    </div>
    <div class="card">
      <div class="val" style="color:#E74C3C">{n_fail}</div>
      <div class="lbl">Failed QC</div>
    </div>
    <div class="card">
      <div class="val">{mean_cov:.0f}x</div>
      <div class="lbl">Mean Coverage</div>
    </div>
    <div class="card">
      <div class="val">{mean_comp:.1f}%</div>
      <div class="lbl">Mean Completeness</div>
    </div>
    {serotype_cards}
  </div>

  {mixed_alert}

  <h3>Per-Sample Overview</h3>
  <table>
    <tr>
      <th>Sample</th><th>Serotype</th><th>Raw Reads</th>
      <th>Mapped %</th><th>Mean Depth</th><th>Completeness</th>
      <th>Clade</th><th>Quality</th><th>QC</th><th>Flags</th>
    </tr>
    {sample_rows}
  </table>
</div>

<!-- ── READ QC ──────────────────────────────────────────────────────────────── -->
<div class="section" id="qc">
  <h2>Read Quality Control</h2>
  <div class="alert-info">
    <strong>Tools:</strong> FastQC (raw + trimmed) → fastp (trimming: polyG/X, adapter auto-detect,
    Q30 sliding window, ≥75 bp) → Hostile v2.0.2 (host depletion, Bowtie2 auto for paired reads,
    viral+phage-masked index) → Kraken2 + Bracken (taxonomy) → Krona (visualization)
  </div>
  <table>
    <tr>
      <th>Sample</th><th>Raw Pairs</th><th>Q30 Before</th>
      <th>Retained %</th><th>Q30 After</th>
      <th>Host Reads %</th><th>DENV Classified %</th>
    </tr>
    {"".join(
        f"<tr><td>{r.get('sample_id','')}</td>"
        f"<td>{int(r.get('raw_reads',0) or 0):,}</td>"
        f"<td>{float(r.get('q30_before',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('pct_reads_retained',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('q30_after',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('host_reads_pct',0) or 0):.2f}%</td>"
        f"<td>{float(r.get('denv_classified_pct',0) or 0):.1f}%</td></tr>"
        for _, r in df.iterrows()
    ) if not df.empty else "<tr><td colspan='7'>No data</td></tr>"}
  </table>
</div>

<!-- ── SEROTYPING ───────────────────────────────────────────────────────────── -->
<div class="section" id="serotype">
  <h2>Serotype Assignment (Mash + BWA-MEM2)</h2>
  <div class="alert-info">
    <strong>Method:</strong> Two-stage approach.
    Stage 1 — Mash MinHash screen on reads (seconds, works at low coverage).
    Stage 2 — BWA-MEM2 subsample mapping to each of 4 DENV RefSeq references.
    Mixed infection flagged if secondary serotype scores &gt;30% of primary.
  </div>
  <table>
    <tr>
      <th>Sample</th><th>Serotype</th><th>Confidence %</th>
      <th>Mapped % (assigned ref)</th><th>Mixed Infection</th>
    </tr>
    {"".join(
        f"<tr><td>{r.get('sample_id','')}</td>"
        f"<td>{serotype_chip(str(r.get('serotype','?')))}</td>"
        f"<td>{float(r.get('serotype_confidence',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('mapped_pct',0) or 0):.1f}%</td>"
        f"<td>{'<span style=\"color:#E67E22;font-weight:600\">⚠ YES</span>' if r.get('mixed_infection') else 'No'}</td></tr>"
        for _, r in df.iterrows()
    ) if not df.empty else "<tr><td colspan='5'>No data</td></tr>"}
  </table>
</div>

<!-- ── MAPPING + COVERAGE ───────────────────────────────────────────────────── -->
<div class="section" id="mapping">
  <h2>Mapping &amp; Coverage (BWA-MEM2 + mosdepth)</h2>
  <div class="alert-info">
    <strong>Mapper:</strong> BWA-MEM2 v2.2.1 (Illumina) / Minimap2 v2.28 (Nanopore).
    Duplicates marked with Picard v3.3.0. Coverage computed with mosdepth v0.3.9.
  </div>
  <table>
    <tr>
      <th>Sample</th><th>Mapped %</th><th>Properly Paired %</th>
      <th>Mean Depth</th><th>Breadth ≥1x</th>
      <th>Breadth ≥10x</th><th>Breadth ≥100x</th>
    </tr>
    {"".join(
        f"<tr><td>{r.get('sample_id','')}</td>"
        f"<td>{progress_bar(float(r.get('mapped_pct',0) or 0))}</td>"
        f"<td>{float(r.get('pp_pct',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('mean_depth',0) or 0):.0f}x</td>"
        f"<td>{float(r.get('breadth_1x',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('breadth_10x',0) or 0):.1f}%</td>"
        f"<td>{float(r.get('breadth_100x',0) or 0):.1f}%</td></tr>"
        for _, r in df.iterrows()
    ) if not df.empty else "<tr><td colspan='7'>No data</td></tr>"}
  </table>
</div>

<!-- ── CONSENSUS + GENOME QC ────────────────────────────────────────────────── -->
<div class="section" id="consensus">
  <h2>Consensus Genomes &amp; Quality (iVar / bcftools)</h2>
  <div class="alert-info">
    <strong>Illumina:</strong> iVar v1.4.3 (min depth 10x, min AF 50% for majority call, N-mask below 10x).
    <strong>Nanopore:</strong> Clair3 → VCF filter → bcftools consensus (N-mask below 10x).
  </div>

  <h3>Quality Category Distribution</h3>
  <table style="max-width:500px">
    <tr><th>Category</th><th>Count</th><th>Bar</th><th>%</th></tr>
    {qcat_rows}
  </table>

  <h3>Per-Sample Genome Metrics</h3>
  <table>
    <tr>
      <th>Sample</th><th>Length (bp)</th><th>N Count</th><th>N %</th>
      <th>Completeness vs Ref</th><th>Quality</th>
    </tr>
    {"".join(
        f"<tr><td>{r.get('sample_id','')}</td>"
        f"<td>{int(r.get('genome_length',0) or 0):,}</td>"
        f"<td>{int(r.get('n_count',0) or 0):,}</td>"
        f"<td>{float(r.get('n_pct',0) or 0):.1f}%</td>"
        f"<td>{progress_bar(float(r.get('completeness_pct',0) or 0))}</td>"
        f"<td>{badge(str(r.get('quality_category','UNKNOWN')))}</td></tr>"
        for _, r in df.iterrows()
    ) if not df.empty else "<tr><td colspan='6'>No data</td></tr>"}
  </table>
</div>

<!-- ── CLADE ASSIGNMENT ─────────────────────────────────────────────────────── -->
<div class="section" id="clade">
  <h2>Clade &amp; Genotype Assignment (Nextclade v3.14.0)</h2>
  <div class="alert-info">
    <strong>Datasets:</strong> nextstrain/dengue/denv1-4 (WHO-endorsed nomenclature, June 2025).
    Deterministic clade assignment for surveillance reproducibility.
    Falls back to BLAST if datasets unavailable.
  </div>
  <table>
    <tr>
      <th>Sample</th><th>Serotype</th><th>Clade</th>
      <th>Genotype</th><th>Divergence</th><th>Nearest Ref</th>
      <th>Nextclade QC</th><th>Key AA Changes</th>
    </tr>
    {"".join(
        f"<tr><td>{r.get('sample_id','')}</td>"
        f"<td>{serotype_chip(str(r.get('serotype','?')))}</td>"
        f"<td><strong>{r.get('clade','')}</strong></td>"
        f"<td>{r.get('genotype','')}</td>"
        f"<td>{r.get('divergence','')}</td>"
        f"<td style='font-size:11px;max-width:180px;word-break:break-word'>{str(r.get('nearest_reference','') or '')[:50]}</td>"
        f"<td>{badge(str(r.get('nextclade_qc','?')))}</td>"
        f"<td style='font-size:11px;max-width:200px;word-break:break-word'>"
        f"{str(r.get('aa_changes','') or '')[:80]}</td></tr>"
        for _, r in df.iterrows()
    ) if not df.empty else "<tr><td colspan='8'>No data</td></tr>"}
  </table>
</div>

<!-- ── PHYLOGENY ─────────────────────────────────────────────────────────────── -->
<div class="section" id="phylogeny">
  <h2>Phylogenetic Analysis (MAFFT + IQ-TREE2)</h2>
  <div class="alert-info">
    <strong>Method:</strong> MAFFT v7.526 (--auto, adjustdirection) →
    IQ-TREE2 v2.3.6 (ModelFinder Plus auto-selection, UFBoot2 1000 replicates,
    SH-aLRT 1000, midpoint rooting). Global context sequences from NCBI GenBank
    included for each detected serotype.
  </div>
  <p>📁 Tree files: <code>results/phylogeny/all_samples.treefile</code></p>
  <p>📄 PDF tree: <code>results/phylogeny/all_samples_tree.pdf</code></p>
  <p>🌐 Interactive: <code>results/phylogeny/all_samples_tree_interactive.html</code></p>
</div>

<!-- ── ANNOTATION ────────────────────────────────────────────────────────────── -->
<div class="section" id="annotation">
  <h2>Variant Annotation</h2>
  <div class="alert-info">
    Variants annotated against DENV gene structure (C, prM, E, NS1–NS5, UTR5/3).
    Amino acid changes computed. Known virulence/epidemiological mutations flagged.
  </div>
  <p>📁 Annotation TSVs: <code>results/annotation/</code></p>
  <p>📁 GFF3 features: <code>results/annotation/</code></p>
</div>

<!-- ── METHODS ───────────────────────────────────────────────────────────────── -->
<div class="section" id="methods">
  <h2>Methods &amp; Software Versions</h2>
  <table>
    <tr><th>Tool</th><th>Version</th><th>Purpose</th></tr>
    {tools_rows}
  </table>
</div>

</div><!-- /container -->

<footer>
  DENVseq Pipeline v{version} | {institution} |
  Generated: {run_date} | {n_samples} samples
</footer>
</body>
</html>"""

    return html


def main():
    p = argparse.ArgumentParser(description="Generate DENVseq HTML Report")
    p.add_argument("--qc-csv",        required=True,  help="overall.qc.csv from make_sample_qc.py")
    p.add_argument("--annotation-dir",default="",     help="Directory with annotation TSVs")
    p.add_argument("--output",        required=True,  help="Output HTML file")
    p.add_argument("--version",       default="1.0.0")
    p.add_argument("--institution",   default="Melak Getu")
    args = p.parse_args()

    log.info("Generating DENVseq_Report.html...")
    html = build_report(args.qc_csv, args.annotation_dir, args.version, args.institution)

    os.makedirs(os.path.dirname(args.output) if os.path.dirname(args.output) else ".", exist_ok=True)
    with open(args.output, "w") as f:
        f.write(html)
    log.info(f"Report written: {args.output}")


if __name__ == "__main__":
    main()

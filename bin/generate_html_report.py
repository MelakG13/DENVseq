#!/usr/bin/env python3
"""
generate_html_report.py — DENV-WGS Step 16
Generates a comprehensive, publication-quality HTML pipeline report
with embedded charts, tables, and QC traffic-light indicators.
"""

import argparse, glob, json, logging, os, sys
from datetime import datetime
from pathlib import Path
import pandas as pd

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>DENV-WGS Pipeline Report — {run_date}</title>
<style>
  :root {{
    --primary: #1F3864;
    --accent:  #2E86C1;
    --pass:    #27AE60;
    --warn:    #F39C12;
    --fail:    #E74C3C;
    --light:   #EAF2FF;
    --border:  #BDC3C7;
    --text:    #2C3E50;
  }}
  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    font-family: 'Segoe UI', Arial, sans-serif;
    font-size: 13px;
    color: var(--text);
    background: #F8F9FA;
  }}
  header {{
    background: linear-gradient(135deg, var(--primary), #2E86C1);
    color: white;
    padding: 32px 40px;
  }}
  header h1 {{ font-size: 24px; margin-bottom: 6px; }}
  header .subtitle {{ opacity: 0.85; font-size: 13px; }}
  nav {{
    background: var(--primary);
    padding: 0 40px;
    display: flex;
    gap: 0;
  }}
  nav a {{
    color: rgba(255,255,255,0.75);
    text-decoration: none;
    padding: 10px 16px;
    font-size: 12px;
    transition: all 0.2s;
  }}
  nav a:hover {{ color: white; background: rgba(255,255,255,0.1); }}
  .container {{ max-width: 1400px; margin: 0 auto; padding: 24px 40px; }}
  .section {{ margin-bottom: 32px; }}
  h2 {{
    font-size: 18px;
    color: var(--primary);
    border-bottom: 2px solid var(--accent);
    padding-bottom: 8px;
    margin-bottom: 16px;
  }}
  h3 {{ font-size: 14px; color: var(--accent); margin: 16px 0 8px; }}
  .summary-grid {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(160px, 1fr));
    gap: 16px;
    margin-bottom: 24px;
  }}
  .metric-card {{
    background: white;
    border: 1px solid var(--border);
    border-radius: 8px;
    padding: 16px;
    text-align: center;
    box-shadow: 0 2px 4px rgba(0,0,0,0.05);
  }}
  .metric-card .value {{
    font-size: 28px;
    font-weight: bold;
    color: var(--accent);
  }}
  .metric-card .label {{
    font-size: 11px;
    color: #666;
    margin-top: 4px;
  }}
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
    background: var(--primary);
    color: white;
    padding: 10px 12px;
    text-align: left;
    font-weight: 600;
    font-size: 11px;
    white-space: nowrap;
  }}
  td {{
    padding: 9px 12px;
    border-bottom: 1px solid #F0F0F0;
    vertical-align: middle;
  }}
  tr:hover {{ background: var(--light); }}
  tr:last-child td {{ border-bottom: none; }}
  .badge {{
    display: inline-block;
    padding: 3px 10px;
    border-radius: 12px;
    font-size: 11px;
    font-weight: 600;
    white-space: nowrap;
  }}
  .badge-pass {{ background: #D5F5E3; color: #1E8449; }}
  .badge-warn {{ background: #FEF9E7; color: #B7770D; border: 1px solid #F9E79F; }}
  .badge-fail {{ background: #FADBD8; color: #A93226; }}
  .badge-hq   {{ background: #D5F5E3; color: #1E8449; }}
  .badge-mq   {{ background: #FEF9E7; color: #B7770D; }}
  .badge-lq   {{ background: #FADBD8; color: #A93226; }}
  .progress-bar {{
    background: #E0E0E0;
    border-radius: 4px;
    height: 8px;
    width: 100%;
    overflow: hidden;
  }}
  .progress-fill {{
    height: 100%;
    border-radius: 4px;
    transition: width 0.3s;
  }}
  .alert {{
    padding: 12px 16px;
    border-radius: 6px;
    margin: 12px 0;
    font-size: 12px;
  }}
  .alert-info  {{ background: #EAF2FF; border-left: 4px solid var(--accent); }}
  .alert-warn  {{ background: #FEF9E7; border-left: 4px solid var(--warn); }}
  .alert-error {{ background: #FADBD8; border-left: 4px solid var(--fail); }}
  footer {{
    background: var(--primary);
    color: rgba(255,255,255,0.7);
    text-align: center;
    padding: 20px;
    font-size: 11px;
    margin-top: 40px;
  }}
  .serotype-denv1 {{ color: #2196F3; font-weight: bold; }}
  .serotype-denv2 {{ color: #F44336; font-weight: bold; }}
  .serotype-denv3 {{ color: #4CAF50; font-weight: bold; }}
  .serotype-denv4 {{ color: #FF9800; font-weight: bold; }}
</style>
</head>
<body>
<header>
  <h1>🦟 DENV-WGS Pipeline Report</h1>
  <div class="subtitle">
    Melak Getu<br>
    Pipeline version: {version} | Run date: {run_date} | Samples: {n_samples}
  </div>
</header>
<nav>
  <a href="#summary">Summary</a>
  <a href="#qc">Quality Control</a>
  <a href="#serotype">Serotyping</a>
  <a href="#mapping">Mapping</a>
  <a href="#consensus">Consensus</a>
  <a href="#clade">Clades</a>
  <a href="#phylogeny">Phylogeny</a>
  <a href="#software">Software</a>
</nav>

<div class="container">

<!-- ── RUN SUMMARY ─────────────────────────────────────────────────────────── -->
<div class="section" id="summary">
  <h2>Run Summary</h2>
  <div class="summary-grid">
    <div class="metric-card">
      <div class="value">{n_samples}</div>
      <div class="label">Total Samples</div>
    </div>
    <div class="metric-card">
      <div class="value" style="color:#27AE60">{n_pass}</div>
      <div class="label">Passed QC</div>
    </div>
    <div class="metric-card">
      <div class="value" style="color:#E74C3C">{n_fail}</div>
      <div class="label">Failed QC</div>
    </div>
    <div class="metric-card">
      <div class="value">{serotype_summary}</div>
      <div class="label">Serotypes Detected</div>
    </div>
    <div class="metric-card">
      <div class="value">{mean_completeness}%</div>
      <div class="label">Mean Completeness</div>
    </div>
    <div class="metric-card">
      <div class="value">{mean_coverage}x</div>
      <div class="label">Mean Coverage</div>
    </div>
  </div>

  {mixed_infection_alert}

  <h3>Per-Sample Summary</h3>
  <table>
    <tr>
      <th>Sample</th><th>Reads (pairs)</th><th>Serotype</th>
      <th>Mean Coverage</th><th>Completeness</th><th>Clade</th>
      <th>Quality</th><th>Status</th>
    </tr>
    {sample_summary_rows}
  </table>
</div>

<!-- ── QUALITY CONTROL ─────────────────────────────────────────────────────── -->
<div class="section" id="qc">
  <h2>Quality Control</h2>
  <div class="alert alert-info">
    <strong>Tools:</strong> FastQC (pre-trim QC) → fastp (trimming) → Hostile (host depletion) → Kraken2 (taxonomy)
  </div>
  <table>
    <tr>
      <th>Sample</th><th>Raw Reads</th><th>Q30 Before (%)</th>
      <th>Retained After Trim (%)</th><th>Q30 After (%)</th>
      <th>Host Reads (%)</th><th>Viral Reads</th><th>Status</th>
    </tr>
    {qc_table_rows}
  </table>
</div>

<!-- ── MAPPING ─────────────────────────────────────────────────────────────── -->
<div class="section" id="mapping">
  <h2>Reference Mapping (BWA-MEM2)</h2>
  <table>
    <tr>
      <th>Sample</th><th>Serotype</th><th>Mapped (%)</th>
      <th>Mean Depth</th><th>Median Depth</th>
      <th>Breadth ≥1x</th><th>Breadth ≥10x</th><th>Breadth ≥100x</th>
    </tr>
    {mapping_table_rows}
  </table>
</div>

<!-- ── CONSENSUS + GENOME QC ──────────────────────────────────────────────── -->
<div class="section" id="consensus">
  <h2>Consensus Genomes &amp; Quality</h2>
  <table>
    <tr>
      <th>Sample</th><th>Length (bp)</th><th>N Count</th><th>N %</th>
      <th>Completeness vs Ref (%)</th><th>Quality Category</th>
    </tr>
    {consensus_table_rows}
  </table>
</div>

<!-- ── CLADE ASSIGNMENT ─────────────────────────────────────────────────────── -->
<div class="section" id="clade">
  <h2>Genotype &amp; Clade Assignment (Nextclade)</h2>
  <table>
    <tr>
      <th>Sample</th><th>Serotype</th><th>Clade</th>
      <th>Genotype</th><th>Divergence</th><th>Nearest Ref</th>
      <th>AA Changes</th><th>QC Status</th>
    </tr>
    {clade_table_rows}
  </table>
</div>

<!-- ── PHYLOGENY ────────────────────────────────────────────────────────────── -->
<div class="section" id="phylogeny">
  <h2>Phylogenetic Analysis (IQ-TREE2)</h2>
  <div class="alert alert-info">
    <strong>Method:</strong> Maximum likelihood phylogeny with automatic model selection
    (ModelFinder Plus), UFBoot2 (1000 replicates), SH-aLRT (1000 replicates),
    midpoint rooting, MAFFT alignment.
    Global context sequences included from NCBI GenBank.
  </div>
  <p>📥 Tree files: <code>results/Phylogeny/all_samples.treefile</code></p>
  <p>🖼 PDF tree: <code>results/Phylogeny/all_samples_tree.pdf</code></p>
  <p>🌐 Interactive: <code>results/Phylogeny/all_samples_tree_interactive.html</code></p>
</div>

<!-- ── SOFTWARE ─────────────────────────────────────────────────────────────── -->
<div class="section" id="software">
  <h2>Software &amp; Methods</h2>
  <table>
    <tr><th>Step</th><th>Tool</th><th>Version</th><th>Rationale</th></tr>
    <tr><td>Raw QC</td><td>FastQC</td><td>0.12.1</td>
        <td>Gold-standard per-read QC with MultiQC integration</td></tr>
    <tr><td>Trimming</td><td>fastp</td><td>0.23.4</td>
        <td>Fastest trimmer; polyG/X trimming for NovaSeq; auto adapter detection</td></tr>
    <tr><td>Host depletion</td><td>Hostile</td><td>2.0.2</td>
        <td>viral+phage-masked index (rs-viral-202401_ml-phage-202401); Bowtie2 default for paired reads; &lt;0.001% false-positive DENV read removal</td></tr>
    <tr><td>Taxonomy</td><td>Kraken2 + Bracken</td><td>2.1.3 / 2.9</td>
        <td>Fastest accurate k-mer classifier; &gt;95% sensitivity for DENV</td></tr>
    <tr><td>Serotyping</td><td>Mash + BWA-MEM2</td><td>2.3 / 2.2.1</td>
        <td>MinHash for rapid triage; mapping confirmation for accuracy</td></tr>
    <tr><td>Mapping</td><td>BWA-MEM2</td><td>2.2.1</td>
        <td>AVX512 SIMD; best sensitivity for Illumina reads on 10.7kb DENV genome</td></tr>
    <tr><td>Duplicates</td><td>Picard MarkDuplicates</td><td>3.3.0</td>
        <td>Industry standard; optical + PCR duplicate flagging</td></tr>
    <tr><td>Variant calling</td><td>iVar</td><td>1.4.3</td>
        <td>Purpose-built for viral WGS; amplicon support; intrahost variant detection</td></tr>
    <tr><td>Consensus</td><td>iVar consensus</td><td>1.4.3</td>
        <td>Integrated with variant calling; N-masking of low-coverage positions</td></tr>
    <tr><td>Clade assignment</td><td>Nextclade</td><td>3.14.0</td>
        <td>WHO-recommended; curated DENV1-4 datasets; deterministic clade nomenclature</td></tr>
    <tr><td>Alignment</td><td>MAFFT</td><td>7.526</td>
        <td>Best accuracy for divergent sequences (30-35% inter-serotype divergence)</td></tr>
    <tr><td>Phylogeny</td><td>IQ-TREE2</td><td>2.3.3</td>
        <td>Automatic model selection; UFBoot2; most accurate ML tree for virology</td></tr>
    <tr><td>Coverage</td><td>mosdepth</td><td>0.3.9</td>
        <td>Fastest per-base depth tool; quantised coverage bins</td></tr>
    <tr><td>QC report</td><td>MultiQC</td><td>1.27</td>
        <td>Standard aggregation; native support for all pipeline tools</td></tr>
  </table>
</div>

</div><!-- /container -->

<footer>
  DENV-WGS Pipeline v{version} | Melak Getu |
  Generated: {run_date} | {n_samples} samples processed
</footer>
</body>
</html>"""


def badge(text: str, force_class: str = None) -> str:
    t = str(text).upper()
    if force_class:
        cls = force_class
    elif any(x in t for x in ["PASS","HIGH_QUALITY","GOOD","COMPLETE"]):
        cls = "pass"
    elif any(x in t for x in ["WARN","MEDIUM"]):
        cls = "warn"
    elif any(x in t for x in ["FAIL","FAILED","LOW_QUALITY","ERROR"]):
        cls = "fail"
    else:
        cls = "pass"
    return f'<span class="badge badge-{cls}">{text}</span>'


def progress(value: float, max_val: float = 100) -> str:
    pct  = min(100, value / max_val * 100)
    color = ("#27AE60" if pct >= 90 else "#F39C12" if pct >= 70 else "#E74C3C")
    return (f'<div class="progress-bar">'
            f'<div class="progress-fill" style="width:{pct:.0f}%;background:{color}"></div>'
            f'</div><small>{value:.1f}%</small>')


def serotype_badge(st: str) -> str:
    cls = st.lower().replace("-","")
    return f'<span class="serotype-{cls}">{st}</span>'


def find_nextclade_tsv(results_dir: str, sample: str) -> str:
    candidates = [
        os.path.join(results_dir, "Clade_Assignment", f"{sample}_nextclade.tsv"),
        os.path.join(results_dir, "Clade_Assignment", f"{sample}.nextclade.tsv"),
        os.path.join(results_dir, "nextclade", f"{sample}_nextclade.tsv"),
        os.path.join(results_dir, "nextclade", f"{sample}.nextclade.tsv"),
    ]
    for path in candidates:
        if os.path.exists(path):
            return path
    return ""


def collect_data(results_dir: str, samples: list) -> dict:
    data = {s: {} for s in samples}
    for s in samples:
        # Validation
        jf = os.path.join(results_dir, "QC", f"{s}_validation.json")
        data[s]["valid"] = json.load(open(jf)) if os.path.exists(jf) else {}
        # fastp
        jf = os.path.join(results_dir, "QC", f"{s}_fastp.json")
        data[s]["fastp"] = json.load(open(jf)) if os.path.exists(jf) else {}
        # Hostile stats
        jf = os.path.join(results_dir, "Dehost", f"{s}_hostile_stats.json")
        data[s]["dehost"] = json.load(open(jf)) if os.path.exists(jf) else {}
        # Serotype
        jf = os.path.join(results_dir, "Serotyping", f"{s}_serotype.json")
        data[s]["serotype"] = json.load(open(jf)) if os.path.exists(jf) else {}
        # Coverage
        jf = os.path.join(results_dir, "Coverage", f"{s}_coverage_stats.json")
        data[s]["coverage"] = json.load(open(jf)) if os.path.exists(jf) else {}
        # Genome QC
        jf = os.path.join(results_dir, "Consensus", f"{s}_genome_qc.json")
        data[s]["genome_qc"] = json.load(open(jf)) if os.path.exists(jf) else {}
        # Clade
        tf = find_nextclade_tsv(results_dir, s)
        if tf:
            try:
                df = pd.read_csv(tf, sep="\t")
                data[s]["clade"] = dict(df.iloc[0]) if len(df) > 0 else {}
            except: data[s]["clade"] = {}
        else:
            data[s]["clade"] = {}
        # flagstat
        ff = os.path.join(results_dir, "Mapping", f"{s}.flagstat")
        flagstat = {"mapped_pct": 0}
        if os.path.exists(ff):
            total = mapped = 0
            for line in open(ff):
                if "in total" in line: total  = int(line.split()[0])
                if "mapped"   in line and "%" not in line and "primary" not in line:
                    mapped = int(line.split()[0])
            flagstat["mapped_pct"] = mapped / total * 100 if total > 0 else 0
        data[s]["flagstat"] = flagstat
    return data


def build_html(results_dir: str, samples: list, version: str) -> str:
    data = collect_data(results_dir, samples)
    run_date = datetime.now().strftime("%Y-%m-%d %H:%M")

    # Global stats
    n_pass   = sum(1 for s in samples if data[s].get("genome_qc",{}).get("passes_qc", False))
    n_fail   = len(samples) - n_pass
    serotypes = set(data[s].get("serotype",{}).get("serotype","") for s in samples)
    serotypes.discard("")
    mean_cov = (sum(data[s].get("coverage",{}).get("mean_depth",0) for s in samples)
                / len(samples) if samples else 0)
    mean_comp= (sum(data[s].get("genome_qc",{}).get("completeness_vs_ref_pct",0) for s in samples)
                / len(samples) if samples else 0)

    # Mixed infection alert
    mixed = [s for s in samples if data[s].get("serotype",{}).get("mixed_infection")]
    mixed_alert = ""
    if mixed:
        mixed_alert = (f'<div class="alert alert-warn">'
                       f'⚠️ <strong>Possible mixed DENV infections detected:</strong> '
                       f'{", ".join(mixed)}. Manual review recommended.</div>')

    # Sample summary rows
    sum_rows = ""
    for s in samples:
        st   = data[s].get("serotype",{}).get("serotype","?")
        cov  = data[s].get("coverage",{}).get("mean_depth",0)
        comp = data[s].get("genome_qc",{}).get("completeness_vs_ref_pct",0)
        cat  = data[s].get("genome_qc",{}).get("quality_category","?")
        cld  = data[s].get("clade",{}).get("clade","?")
        reads= data[s].get("valid",{}).get("total_read_pairs",0)
        passes = data[s].get("genome_qc",{}).get("passes_qc",False)
        sum_rows += (
            f"<tr><td><strong>{s}</strong></td>"
            f"<td>{reads:,}</td>"
            f"<td>{serotype_badge(st)}</td>"
            f"<td>{cov:.0f}x</td>"
            f"<td>{progress(comp)}</td>"
            f"<td>{cld}</td>"
            f"<td>{badge(cat)}</td>"
            f"<td>{badge('PASS' if passes else 'FAIL')}</td></tr>\n"
        )

    # QC rows
    qc_rows = ""
    for s in samples:
        bf = data[s].get("fastp",{}).get("summary",{}).get("before_filtering",{})
        af = data[s].get("fastp",{}).get("summary",{}).get("after_filtering",{})
        br = data[s].get("fastp",{}).get("filtering_result",{})
        hp = data[s].get("dehost",{}).get("host_pct",0)
        rb = bf.get("total_reads",0)
        ra = af.get("total_reads",0)
        ret= ra/rb*100 if rb>0 else 0
        q30b = bf.get("q30_rate",0)*100
        q30a = af.get("q30_rate",0)*100
        qc_rows += (
            f"<tr><td>{s}</td><td>{rb:,}</td>"
            f"<td>{q30b:.1f}%</td><td>{ret:.1f}%</td><td>{q30a:.1f}%</td>"
            f"<td>{hp:.2f}%</td><td>{ra:,}</td>"
            f"<td>{badge('PASS' if q30a>=90 and ret>=50 else 'WARN')}</td></tr>\n"
        )

    # Mapping rows
    map_rows = ""
    for s in samples:
        st  = data[s].get("serotype",{}).get("serotype","?")
        cov = data[s].get("coverage",{})
        mpct= data[s].get("flagstat",{}).get("mapped_pct",0)
        map_rows += (
            f"<tr><td>{s}</td><td>{serotype_badge(st)}</td>"
            f"<td>{progress(mpct)}</td>"
            f"<td>{cov.get('mean_depth',0):.0f}x</td>"
            f"<td>{cov.get('median_depth',0):.0f}x</td>"
            f"<td>{cov.get('breadth_1x',0):.1f}%</td>"
            f"<td>{cov.get('breadth_10x',0):.1f}%</td>"
            f"<td>{cov.get('breadth_100x',0):.1f}%</td></tr>\n"
        )

    # Consensus rows
    con_rows = ""
    for s in samples:
        g = data[s].get("genome_qc",{})
        cat = g.get("quality_category","?")
        cat_cls = {"HIGH_QUALITY":"hq","MEDIUM_QUALITY":"mq",
                   "LOW_QUALITY":"lq","FAILED":"fail"}.get(cat,"fail")
        con_rows += (
            f"<tr><td>{s}</td>"
            f"<td>{g.get('genome_length',0):,}</td>"
            f"<td>{g.get('n_count',0):,}</td>"
            f"<td>{g.get('n_percent',0):.1f}%</td>"
            f"<td>{progress(g.get('completeness_vs_ref_pct',0))}</td>"
            f"<td><span class='badge badge-{cat_cls}'>{cat}</span></td></tr>\n"
        )

    # Clade rows
    cld_rows = ""
    for s in samples:
        st = data[s].get("serotype",{}).get("serotype","?")
        cl = data[s].get("clade",{})
        qc = cl.get("qc.overallStatus", cl.get("qc_overall_status","?"))
        cld_rows += (
            f"<tr><td>{s}</td><td>{serotype_badge(st)}</td>"
            f"<td>{cl.get('clade','?')}</td>"
            f"<td>{cl.get('genotype',cl.get('clade','?'))}</td>"
            f"<td>{cl.get('divergence', cl.get('divergence', ''))}</td>"
            f"<td style='font-size:11px'>{cl.get('nearest_reference', cl.get('nearestNodeName', ''))[:50]}</td>"
            f"<td style='font-size:11px'>{cl.get('aaSubstitutions',cl.get('aa_substitutions',''))[:60]}</td>"
            f"<td>{badge(qc if qc else 'unknown')}</td></tr>\n"
        )

    return HTML_TEMPLATE.format(
        run_date         = run_date,
        version          = version,
        n_samples        = len(samples),
        n_pass           = n_pass,
        n_fail           = n_fail,
        serotype_summary = "/".join(sorted(serotypes)) or "N/A",
        mean_completeness= f"{mean_comp:.1f}",
        mean_coverage    = f"{mean_cov:.0f}",
        mixed_infection_alert = mixed_alert,
        sample_summary_rows   = sum_rows,
        qc_table_rows         = qc_rows,
        mapping_table_rows    = map_rows,
        consensus_table_rows  = con_rows,
        clade_table_rows      = cld_rows,
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results-dir",       required=True)
    p.add_argument("--samples",           nargs="+", required=True)
    p.add_argument("--output",            required=True)
    p.add_argument("--pipeline-version",  default="1.0.0")
    args = p.parse_args()

    log.info(f"Generating HTML report for {len(args.samples)} samples...")
    html = build_html(args.results_dir, args.samples, args.pipeline_version)

    os.makedirs(os.path.dirname(args.output), exist_ok=True)
    with open(args.output, "w") as f:
        f.write(html)
    log.info(f"HTML report written to {args.output}")


if __name__ == "__main__":
    main()

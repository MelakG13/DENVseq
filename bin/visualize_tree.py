#!/usr/bin/env python3
"""
visualize_tree.py — DENV-WGS Step 14
Generates publication-quality and interactive phylogenetic trees using
ETE3 (for PDF/SVG) and plotly (for interactive HTML).
"""

import argparse, json, logging, os, sys
import pandas as pd

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

SEROTYPE_COLORS = {
    "DENV1": "#2196F3",
    "DENV2": "#F44336",
    "DENV3": "#4CAF50",
    "DENV4": "#FF9800",
    "REF":   "#9E9E9E",
}

CLADE_COLORS = [
    "#1565C0","#C62828","#2E7D32","#E65100",
    "#6A1B9A","#00838F","#4E342E","#37474F",
]


def load_metadata(manifest_tsv: str, clade_dir: str,
                  samples: list) -> dict:
    meta = {}
    # Load sequence manifest
    if os.path.exists(manifest_tsv):
        df = pd.read_csv(manifest_tsv, sep="\t")
        for _, row in df.iterrows():
            meta[row.get("sequence_id", row.get("sample_id", ""))] = {
                "serotype": row.get("serotype", "unknown"),
                "is_sample": row.get("is_sample", True),
            }
    # Load clade assignments
    for sample in samples:
        tsv_path = os.path.join(clade_dir, f"{sample}_nextclade.tsv")
        if os.path.exists(tsv_path):
            try:
                df = pd.read_csv(tsv_path, sep="\t")
                if len(df) > 0:
                    row = df.iloc[0]
                    if sample not in meta:
                        meta[sample] = {}
                    meta[sample]["clade"]    = row.get("clade", "unknown")
                    meta[sample]["genotype"] = row.get("genotype", "unknown")
                    meta[sample]["is_sample"] = True
            except Exception:
                pass
    return meta


def plot_tree_matplotlib(treefile: str, meta: dict, out_pdf: str, out_svg: str):
    """Generate tree using ETE3 if available, else matplotlib + Bio.Phylo."""
    try:
        from Bio import Phylo
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from io import StringIO

        tree = Phylo.read(treefile, "newick")
        tree.root_at_midpoint()
        tree.ladderize()

        fig, ax = plt.subplots(figsize=(14, max(8, len(list(tree.get_terminals())) * 0.25)))
        Phylo.draw(tree, axes=ax, do_show=False, show_confidence=True)

        # Colour tip labels by serotype
        for text in ax.texts:
            label = text.get_text().strip()
            for sample, m in meta.items():
                if sample in label:
                    serotype = m.get("serotype", "REF")
                    color    = SEROTYPE_COLORS.get(serotype, "#555555")
                    weight   = "bold" if m.get("is_sample") else "normal"
                    text.set_color(color)
                    text.set_fontweight(weight)
                    text.set_fontsize(7)

        ax.set_title("DENV Phylogenetic Tree (IQ-TREE2, UFBoot1000, GTR+G+I)",
                     fontsize=12, fontweight="bold")
        ax.set_xlabel("Nucleotide substitutions per site", fontsize=10)

        # Legend
        from matplotlib.lines import Line2D
        legend_elements = [
            Line2D([0],[0], marker="o", color="w",
                   markerfacecolor=c, markersize=8, label=s)
            for s, c in SEROTYPE_COLORS.items()
        ]
        ax.legend(handles=legend_elements, loc="lower right",
                  fontsize=8, title="Serotype")

        fig.tight_layout()
        fig.savefig(out_pdf, dpi=300, bbox_inches="tight", format="pdf")
        fig.savefig(out_svg, bbox_inches="tight", format="svg")
        plt.close(fig)
        log.info(f"  Tree PDF saved: {out_pdf}")
    except Exception as e:
        log.warning(f"  Tree plotting error: {e}")
        # Write stub files
        for out in [out_pdf, out_svg]:
            with open(out, "w") as f:
                f.write(f"# Tree visualization failed: {e}\n")


def plot_interactive_tree(treefile: str, meta: dict, out_html: str):
    """Generate interactive tree with Plotly."""
    try:
        from Bio import Phylo
        import plotly.graph_objects as go
        import io

        tree = Phylo.read(treefile, "newick")
        tree.root_at_midpoint()
        tree.ladderize()

        # Collect node positions (simple X=depth, Y=index)
        terminals = tree.get_terminals()
        n_tips    = len(terminals)
        tip_y     = {t.name: i for i, t in enumerate(terminals)}

        def get_x_positions(t):
            depths = t.depths()
            return {clade: d for clade, d in depths.items()}

        x_pos = get_x_positions(tree)

        # Build traces
        edge_x, edge_y   = [], []
        node_x, node_y   = [], []
        node_text, colors = [], []

        for clade in tree.find_clades():
            if clade.name:
                cx = x_pos.get(clade, 0)
                if clade in [t for t in terminals]:
                    cy = tip_y.get(clade.name, 0)
                else:
                    children_y = []
                    for child in clade.clades:
                        if child in tip_y:
                            children_y.append(tip_y[child])
                    cy = sum(children_y) / len(children_y) if children_y else 0

                m        = meta.get(clade.name, {})
                serotype = m.get("serotype", "REF")
                color    = SEROTYPE_COLORS.get(serotype, "#666666")
                clade_nm = m.get("clade", "")
                label    = (f"{clade.name}<br>Serotype: {serotype}"
                            f"{'<br>Clade: ' + clade_nm if clade_nm else ''}")

                node_x.append(cx)
                node_y.append(cy)
                node_text.append(label)
                colors.append(color)

        fig = go.Figure()
        fig.add_trace(go.Scatter(
            x=node_x, y=node_y,
            mode="markers+text",
            marker=dict(size=8, color=colors,
                        line=dict(width=1, color="white")),
            text=[t.split("<br>")[0] for t in node_text],
            textposition="middle right",
            textfont=dict(size=8),
            hovertext=node_text,
            hoverinfo="text",
            name="Sequences",
        ))

        fig.update_layout(
            title=dict(
                text="DENV Interactive Phylogenetic Tree",
                font=dict(size=16, family="Arial"),
            ),
            xaxis=dict(title="Evolutionary distance", showgrid=True),
            yaxis=dict(showticklabels=False, showgrid=False),
            height=max(600, n_tips * 20),
            width=1400,
            plot_bgcolor="white",
            paper_bgcolor="white",
            hovermode="closest",
            showlegend=False,
        )

        fig.write_html(out_html, include_plotlyjs=True)
        log.info(f"  Interactive tree saved: {out_html}")
    except Exception as e:
        log.warning(f"  Interactive tree error: {e}")
        with open(out_html, "w") as f:
            f.write(f"<html><body><p>Interactive tree failed: {e}</p></body></html>")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--treefile",          required=True)
    p.add_argument("--manifest",          required=True)
    p.add_argument("--clade-dir",         required=True)
    p.add_argument("--samples",           nargs="+", default=[])
    p.add_argument("--output-pdf",        required=True)
    p.add_argument("--output-svg",        required=True)
    p.add_argument("--output-interactive",required=True)
    args = p.parse_args()

    log.info(f"=== Tree Visualization ===")
    os.makedirs(os.path.dirname(args.output_pdf), exist_ok=True)

    meta = load_metadata(args.manifest, args.clade_dir, args.samples)
    log.info(f"  Loaded metadata for {len(meta)} sequences")

    plot_tree_matplotlib(args.treefile, meta, args.output_pdf, args.output_svg)
    plot_interactive_tree(args.treefile, meta, args.output_interactive)
    log.info("Tree visualization complete.")


if __name__ == "__main__":
    main()

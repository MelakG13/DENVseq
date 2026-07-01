#!/usr/bin/env python3
"""
plot_coverage.py — DENV-WGS Step 18
Generates publication-quality coverage, depth, and variant plots.
"""

import argparse, json, logging, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec

logging.basicConfig(level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# DENV protein colour map (consistent across all plots)
GENE_COLORS = {
    "UTR5":  "#BBBBBB",
    "C":     "#E8F4FD",
    "prM":   "#AED6F1",
    "E":     "#2E86C1",
    "NS1":   "#1A8A4A",
    "NS2A":  "#52BE80",
    "NS2B":  "#A9DFBF",
    "NS3":   "#E67E22",
    "NS4A":  "#F0B27A",
    "NS4B":  "#E59866",
    "NS5":   "#C0392B",
    "UTR3":  "#BBBBBB",
}

DENV_GENE_COORDS = {
    "DENV1": [
        ("UTR5",(1,96)),("C",(97,438)),("prM",(439,735)),("E",(936,2421)),
        ("NS1",(2422,3477)),("NS2A",(3478,4128)),("NS2B",(4129,4521)),
        ("NS3",(4522,6375)),("NS4A",(6376,6825)),("NS4B",(6829,7572)),
        ("NS5",(7573,10269)),("UTR3",(10270,10735)),
    ],
    "DENV2": [
        ("UTR5",(1,96)),("C",(97,435)),("prM",(436,732)),("E",(934,2418)),
        ("NS1",(2419,3474)),("NS2A",(3475,4122)),("NS2B",(4123,4512)),
        ("NS3",(4513,6366)),("NS4A",(6367,6816)),("NS4B",(6820,7563)),
        ("NS5",(7564,10259)),("UTR3",(10260,10723)),
    ],
    "DENV3": [
        ("UTR5",(1,96)),("C",(97,435)),("prM",(436,732)),("E",(934,2418)),
        ("NS1",(2419,3474)),("NS2A",(3475,4122)),("NS2B",(4123,4512)),
        ("NS3",(4513,6366)),("NS4A",(6367,6816)),("NS4B",(6820,7563)),
        ("NS5",(7564,10259)),("UTR3",(10260,10707)),
    ],
    "DENV4": [
        ("UTR5",(1,101)),("C",(102,440)),("prM",(441,737)),("E",(939,2422)),
        ("NS1",(2423,3477)),("NS2A",(3478,4128)),("NS2B",(4129,4518)),
        ("NS3",(4519,6369)),("NS4A",(6370,6819)),("NS4B",(6823,7566)),
        ("NS5",(7567,10262)),("UTR3",(10263,10649)),
    ],
}


def parse_depth(depth_file: str):
    positions, depths = [], []
    with open(depth_file) as f:
        for line in f:
            p = line.strip().split("\t")
            if len(p) >= 3:
                positions.append(int(p[1]))
                depths.append(int(p[2]))
    return np.array(positions), np.array(depths)


def add_gene_track(ax, serotype: str, genome_len: int, height: float = 0.6):
    """Add DENV gene annotation track to axes."""
    genes = DENV_GENE_COORDS.get(serotype, DENV_GENE_COORDS["DENV1"])
    ax.set_xlim(1, genome_len)
    ax.set_ylim(0, 1)
    ax.set_yticks([])
    for gene, (start, end) in genes:
        width  = end - start
        color  = GENE_COLORS.get(gene, "#CCCCCC")
        rect   = mpatches.FancyBboxPatch(
            (start, 0.2), width, height,
            boxstyle="round,pad=0.01",
            linewidth=0.5, edgecolor="white",
            facecolor=color
        )
        ax.add_patch(rect)
        if width > 200:
            ax.text(
                start + width / 2, 0.5, gene,
                ha="center", va="center",
                fontsize=6, fontweight="bold",
                color="white" if gene in ("E", "NS3", "NS5") else "black"
            )
    ax.set_xlabel("")
    ax.spines[:].set_visible(False)


def plot_coverage(sample: str, serotype: str, positions, depths,
                  out_pdf: str, out_png: str,
                  min_depth: int = 10, preferred_depth: int = 100):
    genome_len = int(positions[-1]) if len(positions) > 0 else 10735
    fig = plt.figure(figsize=(16, 10))
    fig.suptitle(f"Coverage Analysis — {sample} ({serotype})",
                 fontsize=14, fontweight="bold", y=0.98)

    gs = GridSpec(4, 1, figure=fig,
                  height_ratios=[1, 4, 2, 0.8],
                  hspace=0.05)

    # ── Gene track ────────────────────────────────────────────────────────────
    ax_genes = fig.add_subplot(gs[0])
    add_gene_track(ax_genes, serotype, genome_len)
    ax_genes.set_title("DENV Genome Structure", fontsize=9, pad=2)

    # ── Depth plot ────────────────────────────────────────────────────────────
    ax_depth = fig.add_subplot(gs[1], sharex=ax_genes)

    # Smooth with 50bp rolling mean
    smooth_depths = np.convolve(depths, np.ones(50) / 50, mode="same")

    # Colour by coverage tier
    ax_depth.fill_between(positions, depths,
                          where=depths < min_depth,
                          color="#D32F2F", alpha=0.7,
                          label=f"< {min_depth}x (masked)")
    ax_depth.fill_between(positions, depths,
                          where=(depths >= min_depth) & (depths < preferred_depth),
                          color="#FFA726", alpha=0.6,
                          label=f"{min_depth}–{preferred_depth}x")
    ax_depth.fill_between(positions, depths,
                          where=depths >= preferred_depth,
                          color="#388E3C", alpha=0.5,
                          label=f"≥ {preferred_depth}x")
    ax_depth.plot(positions, smooth_depths,
                  color="navy", linewidth=0.8, alpha=0.9,
                  label="50bp rolling mean")

    # Thresholds
    ax_depth.axhline(min_depth,       color="#D32F2F", ls="--",
                     lw=0.8, label=f"{min_depth}x threshold")
    ax_depth.axhline(preferred_depth, color="#F57C00", ls="--",
                     lw=0.8, label=f"{preferred_depth}x threshold")

    mean_d = np.mean(depths)
    ax_depth.axhline(mean_d, color="navy", ls=":",
                     lw=0.8, label=f"Mean {mean_d:.0f}x")

    ax_depth.set_ylabel("Depth (reads)", fontsize=9)
    ax_depth.set_yscale("log")
    ax_depth.set_ylim(bottom=1)
    ax_depth.legend(loc="upper right", fontsize=7, ncol=3)
    ax_depth.grid(True, alpha=0.3)
    ax_depth.tick_params(labelbottom=False)

    # ── Cumulative breadth ────────────────────────────────────────────────────
    ax_brd = fig.add_subplot(gs[2], sharex=ax_genes)
    thresholds = [1, 5, 10, 20, 50, 100, 200, 500]
    breadths   = [np.mean(depths >= t) * 100 for t in thresholds]
    ax_brd.plot(range(len(thresholds)), breadths,
                "o-", color="steelblue", lw=2, ms=5)
    ax_brd.set_xticks(range(len(thresholds)))
    ax_brd.set_xticklabels([f"{t}x" for t in thresholds], fontsize=8)
    ax_brd.set_ylabel("Genome Breadth (%)", fontsize=9)
    ax_brd.set_ylim(0, 105)
    ax_brd.axhline(95, color="green",  ls="--", lw=0.8, alpha=0.7)
    ax_brd.axhline(80, color="orange", ls="--", lw=0.8, alpha=0.7)
    ax_brd.grid(True, alpha=0.3)
    ax_brd.set_xlabel("Coverage Threshold", fontsize=9)
    # Annotate values
    for i, (t, b) in enumerate(zip(thresholds, breadths)):
        ax_brd.annotate(f"{b:.0f}%", (i, b),
                        textcoords="offset points",
                        xytext=(0, 5), ha="center", fontsize=7)

    # ── Summary text ──────────────────────────────────────────────────────────
    ax_sum = fig.add_subplot(gs[3])
    ax_sum.axis("off")
    b10  = np.mean(depths >= 10)  * 100
    b100 = np.mean(depths >= 100) * 100
    n_masked = np.sum(depths < min_depth)
    summary = (
        f"Sample: {sample}  |  Serotype: {serotype}  |  "
        f"Genome: {genome_len:,} bp  |  Mean: {mean_d:.0f}x  |  "
        f"Median: {np.median(depths):.0f}x  |  "
        f"Breadth≥10x: {b10:.1f}%  |  Breadth≥100x: {b100:.1f}%  |  "
        f"Masked (<{min_depth}x): {n_masked:,} bp"
    )
    ax_sum.text(0.5, 0.5, summary, transform=ax_sum.transAxes,
                ha="center", va="center", fontsize=8,
                bbox=dict(boxstyle="round,pad=0.4",
                          facecolor="#EAF2FB", edgecolor="#2E86C1"))

    plt.tight_layout()
    fig.savefig(out_pdf, dpi=300, bbox_inches="tight", format="pdf")
    fig.savefig(out_png, dpi=150, bbox_inches="tight", format="png")
    plt.close(fig)
    log.info(f"  Coverage plots saved: {out_pdf}, {out_png}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--depth",         required=True)
    p.add_argument("--serotype-json", required=True)
    p.add_argument("--sample",        required=True)
    p.add_argument("--output-pdf",    required=True)
    p.add_argument("--output-png",    required=True)
    p.add_argument("--min-depth",     type=int, default=10)
    p.add_argument("--preferred",     type=int, default=100)
    args = p.parse_args()

    with open(args.serotype_json) as f:
        st_data = json.load(f)
    serotype = st_data.get("serotype", "DENV1")

    log.info(f"Plotting coverage for {args.sample} ({serotype})...")
    positions, depths = parse_depth(args.depth)

    os.makedirs(os.path.dirname(args.output_pdf), exist_ok=True)
    plot_coverage(
        sample         = args.sample,
        serotype       = serotype,
        positions      = positions,
        depths         = depths,
        out_pdf        = args.output_pdf,
        out_png        = args.output_png,
        min_depth      = args.min_depth,
        preferred_depth= args.preferred,
    )


if __name__ == "__main__":
    main()

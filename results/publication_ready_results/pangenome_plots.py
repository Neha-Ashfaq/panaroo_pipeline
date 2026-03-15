#!/usr/bin/env python3
"""
Publication-ready pangenome analysis plots from Panaroo output.
Generates six key figures commonly used in pangenomics publications:
  1. Gene category pie chart (core, soft-core, shell, cloud)
  2. Gene category bar chart
  3. Gene presence/absence heatmap
  4. UpSet plot of gene sharing between genomes
  5. Pangenome curve (genes vs. genomes)
  6. Structural variant presence/absence heatmap
"""

import os
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import seaborn as sns
from itertools import combinations
from upsetplot import UpSet
from matplotlib.colors import ListedColormap

# ── Paths ────────────────────────────────────────────────────────────────────
RESULTS_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
OUT_DIR = os.path.dirname(os.path.abspath(__file__))

SUMMARY_FILE = os.path.join(RESULTS_DIR, "summary_statistics.txt")
GPA_RTAB     = os.path.join(RESULTS_DIR, "gene_presence_absence.Rtab")
GPA_CSV      = os.path.join(RESULTS_DIR, "gene_presence_absence.csv")
ROARY_CSV    = os.path.join(RESULTS_DIR, "gene_presence_absence_roary.csv")
STRUCT_RTAB  = os.path.join(RESULTS_DIR, "struct_presence_absence.Rtab")

# ── Style ────────────────────────────────────────────────────────────────────
sns.set_context("paper", font_scale=1.3)
sns.set_style("whitegrid")
plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "axes.edgecolor": "0.2",
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,    # editable text in Illustrator
    "ps.fonttype": 42,
})

CATEGORY_COLORS = {
    "Core genes":      "#2166ac",
    "Soft core genes": "#67a9cf",
    "Shell genes":     "#ef8a62",
    "Cloud genes":     "#b2182b",
}

# ── Helper functions ─────────────────────────────────────────────────────────

def parse_summary(path):
    """Parse Panaroo summary_statistics.txt into a dict."""
    cats = {}
    with open(path) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 3:
                cats[parts[0]] = int(parts[2])
    return cats


def load_rtab(path):
    """Load an Rtab (binary presence/absence) matrix."""
    return pd.read_csv(path, sep="\t", index_col=0)


def nice_genome_name(name):
    """B_fragilis → B. fragilis"""
    parts = name.split("_")
    if len(parts) >= 2:
        return f"{parts[0][0].upper()}. {' '.join(parts[1:])}"
    return name


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 1 – Pie chart of gene categories
# ═════════════════════════════════════════════════════════════════════════════
def plot_pie(summary):
    labels = list(summary.keys())
    sizes  = list(summary.values())
    colors = [CATEGORY_COLORS.get(l, "#999999") for l in labels]

    fig, ax = plt.subplots(figsize=(6, 6))
    wedges, texts, autotexts = ax.pie(
        sizes, labels=None, autopct="%1.1f%%",
        colors=colors, startangle=140,
        pctdistance=0.75, wedgeprops={"edgecolor": "white", "linewidth": 1.5},
    )
    for t in autotexts:
        t.set_fontsize(11)
        t.set_fontweight("bold")
        t.set_color("white")

    ax.legend(
        wedges, [f"{l} ({s:,})" for l, s in zip(labels, sizes)],
        loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=10,
        frameon=False,
    )
    ax.set_title("Pangenome Gene Categories", fontsize=14, fontweight="bold", pad=18)
    fig.savefig(os.path.join(OUT_DIR, "fig1_gene_category_pie.png"))
    fig.savefig(os.path.join(OUT_DIR, "fig1_gene_category_pie.pdf"))
    plt.close(fig)
    print("  ✓ Figure 1 – pie chart")


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 2 – Bar chart of gene categories
# ═════════════════════════════════════════════════════════════════════════════
def plot_bar(summary):
    labels = list(summary.keys())
    sizes  = list(summary.values())
    colors = [CATEGORY_COLORS.get(l, "#999999") for l in labels]

    fig, ax = plt.subplots(figsize=(7, 5))
    bars = ax.bar(labels, sizes, color=colors, edgecolor="white", linewidth=1.2)
    for bar, val in zip(bars, sizes):
        ax.text(
            bar.get_x() + bar.get_width() / 2, bar.get_height() + max(sizes) * 0.01,
            f"{val:,}", ha="center", va="bottom", fontsize=10, fontweight="bold",
        )
    ax.set_ylabel("Number of Genes", fontsize=12)
    ax.set_title("Pangenome Gene Categories", fontsize=14, fontweight="bold")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=25, ha="right", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(os.path.join(OUT_DIR, "fig2_gene_category_bar.png"))
    fig.savefig(os.path.join(OUT_DIR, "fig2_gene_category_bar.pdf"))
    plt.close(fig)
    print("  ✓ Figure 2 – bar chart")


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 3 – Presence/absence heatmap
# ═════════════════════════════════════════════════════════════════════════════
def plot_heatmap(rtab):
    genomes = rtab.columns.tolist()
    n_genomes = len(genomes)

    # classify genes
    gene_sums = rtab.sum(axis=1)
    core_idx  = gene_sums[gene_sums == n_genomes].index
    shell_idx = gene_sums[(gene_sums > 0) & (gene_sums < n_genomes)].index

    # For readability, subsample if too many genes
    max_genes = 100
    if len(shell_idx) > max_genes:
        shell_sample = shell_idx.to_series().sample(max_genes, random_state=42).index
    else:
        shell_sample = shell_idx
    if len(core_idx) > max_genes:
        core_sample = core_idx.to_series().sample(max_genes, random_state=42).index
    else:
        core_sample = core_idx

    subset = pd.concat([rtab.loc[core_sample], rtab.loc[shell_sample]])
    category_labels = (["Core"] * len(core_sample)) + (["Shell/Cloud"] * len(shell_sample))

    pretty = subset.copy()
    pretty.columns = [nice_genome_name(c) for c in pretty.columns]

    cmap = ListedColormap(["#f7f7f7", "#2166ac"])
    fig, ax = plt.subplots(figsize=(4 + n_genomes * 0.8, 10))
    sns.heatmap(
        pretty, cmap=cmap, cbar=False, linewidths=0.0,
        xticklabels=True, yticklabels=False, ax=ax,
    )
    ax.set_xlabel("Genome", fontsize=12)
    ax.set_ylabel(f"Genes (n = {len(subset):,}; sampled)", fontsize=12)
    ax.set_title("Gene Presence / Absence", fontsize=14, fontweight="bold")

    # add side-bar for category
    cat_colors = {"Core": "#2166ac", "Shell/Cloud": "#ef8a62"}
    for i, cat in enumerate(category_labels):
        ax.add_patch(plt.Rectangle((-0.6, i), 0.5, 1, color=cat_colors[cat],
                                   clip_on=False, transform=ax.get_yaxis_transform()))
    from matplotlib.patches import Patch
    legend_elements = [Patch(facecolor=v, label=k) for k, v in cat_colors.items()]
    ax.legend(handles=legend_elements, loc="upper left", bbox_to_anchor=(1.02, 1),
              frameon=False, fontsize=9)

    fig.savefig(os.path.join(OUT_DIR, "fig3_presence_absence_heatmap.png"))
    fig.savefig(os.path.join(OUT_DIR, "fig3_presence_absence_heatmap.pdf"))
    plt.close(fig)
    print("  ✓ Figure 3 – heatmap")


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 4 – UpSet plot of shared gene families
# ═════════════════════════════════════════════════════════════════════════════
def plot_upset(rtab):
    """Manual UpSet-style plot to avoid library compatibility issues."""
    genomes = [nice_genome_name(c) for c in rtab.columns]
    n = len(genomes)

    # Build intersection counts
    bool_df = rtab.astype(bool)
    combo_counts = {}
    for gene_idx in range(len(bool_df)):
        row = bool_df.iloc[gene_idx]
        key = tuple(row.values)
        combo_counts[key] = combo_counts.get(key, 0) + 1

    # Sort by cardinality (count) descending
    combos = sorted(combo_counts.items(), key=lambda x: -x[1])

    n_combos = len(combos)
    fig, (ax_bar, ax_matrix) = plt.subplots(
        2, 1, figsize=(max(8, n_combos * 0.7 + 2), 6),
        gridspec_kw={"height_ratios": [3, 1.2], "hspace": 0.05},
        sharex=True,
    )

    x_pos = np.arange(n_combos)
    counts = [c[1] for c in combos]

    # Bar chart (top)
    ax_bar.bar(x_pos, counts, color="#2166ac", edgecolor="white", width=0.7)
    for i, v in enumerate(counts):
        ax_bar.text(i, v + max(counts) * 0.01, str(v), ha="center", va="bottom",
                    fontsize=8, fontweight="bold")
    ax_bar.set_ylabel("Gene Count", fontsize=11)
    ax_bar.spines[["top", "right", "bottom"]].set_visible(False)
    ax_bar.tick_params(bottom=False)
    ax_bar.set_title("Shared Gene Families (UpSet-Style)", fontsize=14, fontweight="bold")

    # Matrix (bottom)
    for i, (combo, _) in enumerate(combos):
        active = [j for j, v in enumerate(combo) if v]
        inactive = [j for j, v in enumerate(combo) if not v]
        ax_matrix.scatter([i] * len(inactive), inactive, color="#cccccc",
                          s=60, zorder=3, edgecolors="none")
        ax_matrix.scatter([i] * len(active), active, color="#2166ac",
                          s=60, zorder=3, edgecolors="none")
        if len(active) > 1:
            ax_matrix.plot([i, i], [min(active), max(active)], color="#2166ac",
                           lw=2, zorder=2)

    ax_matrix.set_yticks(range(n))
    ax_matrix.set_yticklabels(genomes, fontsize=10)
    ax_matrix.set_xlim(-0.5, n_combos - 0.5)
    ax_matrix.set_ylim(-0.5, n - 0.5)
    ax_matrix.invert_yaxis()
    ax_matrix.spines[["top", "right", "bottom"]].set_visible(False)
    ax_matrix.tick_params(bottom=False)
    ax_matrix.set_xlabel("")
    ax_matrix.grid(False)
    ax_bar.grid(axis="x", visible=False)

    fig.savefig(os.path.join(OUT_DIR, "fig4_upset_plot.png"))
    fig.savefig(os.path.join(OUT_DIR, "fig4_upset_plot.pdf"))
    plt.close(fig)
    print("  ✓ Figure 4 – UpSet plot")


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 5 – Pangenome curve (accumulation / rarefaction)
# ═════════════════════════════════════════════════════════════════════════════
def plot_pangenome_curve(rtab, n_permutations=100):
    genomes = rtab.columns.tolist()
    n = len(genomes)

    pan_means, pan_stds = [], []
    core_means, core_stds = [], []

    rng = np.random.default_rng(42)
    for k in range(1, n + 1):
        pan_counts, core_counts = [], []
        for _ in range(n_permutations):
            sampled = list(rng.choice(genomes, k, replace=False))
            sub = rtab[sampled]
            gene_sums = sub.sum(axis=1)
            pan_counts.append((gene_sums > 0).sum())
            core_counts.append((gene_sums == k).sum())
        pan_means.append(np.mean(pan_counts))
        pan_stds.append(np.std(pan_counts))
        core_means.append(np.mean(core_counts))
        core_stds.append(np.std(core_counts))

    x = np.arange(1, n + 1)
    pan_means  = np.array(pan_means)
    core_means = np.array(core_means)
    pan_stds   = np.array(pan_stds)
    core_stds  = np.array(core_stds)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(x, pan_means, "o-", color="#2166ac", label="Pangenome", lw=2, markersize=7)
    ax.fill_between(x, pan_means - pan_stds, pan_means + pan_stds,
                    color="#2166ac", alpha=0.15)
    ax.plot(x, core_means, "s-", color="#b2182b", label="Core genome", lw=2, markersize=7)
    ax.fill_between(x, core_means - core_stds, core_means + core_stds,
                    color="#b2182b", alpha=0.15)

    ax.set_xlabel("Number of Genomes", fontsize=12)
    ax.set_ylabel("Number of Gene Families", fontsize=12)
    ax.set_title("Pangenome Accumulation Curve", fontsize=14, fontweight="bold")
    ax.set_xticks(x)
    ax.legend(frameon=False, fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(os.path.join(OUT_DIR, "fig5_pangenome_curve.png"))
    fig.savefig(os.path.join(OUT_DIR, "fig5_pangenome_curve.pdf"))
    plt.close(fig)
    print("  ✓ Figure 5 – pangenome curve")


# ═════════════════════════════════════════════════════════════════════════════
# FIGURE 6 – Structural variant presence/absence heatmap
# ═════════════════════════════════════════════════════════════════════════════
def plot_struct_heatmap(struct_rtab):
    pretty = struct_rtab.copy()
    pretty.columns = [nice_genome_name(c) for c in pretty.columns]

    cmap = ListedColormap(["#f7f7f7", "#ef8a62"])
    fig, ax = plt.subplots(figsize=(5 + len(pretty.columns) * 0.5,
                                    max(4, len(pretty) * 0.18)))
    sns.heatmap(
        pretty, cmap=cmap, cbar=False, linewidths=0.5, linecolor="white",
        xticklabels=True, yticklabels=True, ax=ax,
    )
    ax.set_xlabel("Genome", fontsize=12)
    ax.set_ylabel("Structural Variant", fontsize=11)
    ax.set_title("Structural Variant Presence / Absence", fontsize=14, fontweight="bold")
    ax.tick_params(axis="y", labelsize=6)
    fig.savefig(os.path.join(OUT_DIR, "fig6_structural_variants.png"))
    fig.savefig(os.path.join(OUT_DIR, "fig6_structural_variants.pdf"))
    plt.close(fig)
    print("  ✓ Figure 6 – structural variants heatmap")


# ═════════════════════════════════════════════════════════════════════════════
# MAIN
# ═════════════════════════════════════════════════════════════════════════════
def main():
    print("Loading data …")
    summary     = parse_summary(SUMMARY_FILE)
    rtab        = load_rtab(GPA_RTAB)
    struct_rtab = load_rtab(STRUCT_RTAB)

    print(f"  Genomes : {list(rtab.columns)}")
    print(f"  Genes   : {len(rtab):,}")
    print(f"  Struct  : {len(struct_rtab):,}")
    print()
    print("Generating publication-ready figures …")

    plot_pie(summary)
    plot_bar(summary)
    plot_heatmap(rtab)
    plot_upset(rtab)
    plot_pangenome_curve(rtab)
    plot_struct_heatmap(struct_rtab)

    print()
    print(f"All figures saved to: {OUT_DIR}")
    print("  Formats: PNG (300 dpi) + PDF (vector, editable in Illustrator)")


if __name__ == "__main__":
    main()
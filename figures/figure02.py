#!/usr/bin/env python3
"""Draw Figure 2, phylogeny, COG enrichment and pooled network from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from Bio import Phylo
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "figure02"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "figure02.pdf"
matplotlib.rcParams.update({"pdf.fonttype": 42})

PHYLUM_COLORS = {
    "Bacteroidota": "#F3C46B",
    "Bacillota": "#C9B6FF",
    "Actinomycetota": "#7FD3E6",
    "Pseudomonadota": "#F28CB1",
    "Desulfobacterota": "#8FD19E",
    "Fusobacteriota": "#F6A66A",
}
RINGS = {"plasmid": "#8FB389", "HGT_within": "#82A8D8"}


def draw_phylogeny(ax):
    metadata = pd.read_csv(data_dir / "tree_annotations.csv", dtype=str)
    metadata["label"] = metadata.Genome_file.str.strip().str.replace(r"\.fa$", "", regex=True)
    metadata = metadata.drop_duplicates("label").set_index("label")
    tree = Phylo.read(data_dir / "bac120.tree", "newick")

    def retain(node):
        if node.is_terminal():
            node.name = (node.name or "").strip("'").removesuffix(".fa")
            return node if node.name in metadata.index else None
        children = [kept for child in node.clades if (kept := retain(child)) is not None]
        if len(children) == 1:
            child, = children
            child.branch_length = (node.branch_length or 0) + (child.branch_length or 0)
            return child
        node.clades = children
        return node if children else None

    tree.root = retain(tree.root)
    tips = tree.get_terminals()
    if len(tips) < 10:
        raise ValueError(f"Only {len(tips)} annotated tree tips")
    tree.root.branch_length = 0
    depths = tree.depths()
    outer = max(depths.values())
    step = np.deg2rad(336) / len(tips)
    tip_angles = np.deg2rad(12) + step * (np.arange(len(tips)) + 0.5)
    angles = dict(zip(tips, tip_angles))
    phyla = {tip: metadata.at[tip.name, "Phylum"] for tip in tips}
    segments = []
    colors = []

    for node in tree.find_clades(order="postorder"):
        if node.is_terminal():
            continue
        children = node.clades
        left, right = angles[children[0]], angles[children[-1]]
        angles[node] = (left + right) / 2
        taxa = {phyla[child] for child in children}
        phyla[node] = next(iter(taxa)) if len(taxa) == 1 else None
        arc = np.linspace(left, right, max(2, int((right - left) * 55)))
        radius = depths[node]
        segments.append(radius * np.column_stack((np.cos(arc), np.sin(arc))))
        colors.append(PHYLUM_COLORS.get(phyla[node], "#999999"))
        for child in children:
            angle = angles[child]
            unit = np.array([np.cos(angle), np.sin(angle)])
            segments.append(np.stack((unit * radius, unit * depths[child])))
            colors.append(PHYLUM_COLORS.get(phyla[child], "#999999"))

    ax.add_collection(LineCollection(segments, colors=colors, linewidths=0.36))
    unit_vectors = np.column_stack((np.cos(tip_angles), np.sin(tip_angles)))
    plotted_metadata = metadata.loc[[tip.name for tip in tips]]
    for index, (column, color) in enumerate(RINGS.items()):
        positive = pd.to_numeric(plotted_metadata[column], errors="coerce").gt(0).to_numpy()
        radius = outer * (1.055 + index * 0.042)
        radial_marks = np.stack((unit_vectors * radius, unit_vectors * (radius + outer * 0.018)), axis=1)
        ax.add_collection(LineCollection(radial_marks[positive], colors=color, linewidths=0.28))
    extent = outer * 1.15
    ax.set(xlim=(-extent, extent), ylim=(-extent, extent), aspect="equal")
    ax.axis("off")
    legend = [
        Line2D([], [], color=color, lw=2, label=phylum)
        for phylum, color in PHYLUM_COLORS.items()
    ]
    ax.legend(handles=legend, loc="upper center", bbox_to_anchor=(0.5, 0), ncol=2, frameon=False, fontsize=8)
    print(f"Plotted {len(tips):,} annotated tree tips")


def plot_cog(ax):
    data = pd.read_csv(data_dir / "cog_enrichment.csv")
    data = data.loc[data.scope.eq("all")].copy()
    zero = data.hgt_category_assignments.eq(0) & data.non_scope_background_category_CDS.gt(0)
    data.loc[zero, "log2_enrichment"] = -5.35
    data = data.dropna(subset=["log2_enrichment"]).sort_values("log2_enrichment")
    y = np.arange(len(data))
    log_fold = data.log2_enrichment
    ax.barh(y, log_fold, color=np.where(log_fold >= 0, "#3B8F87", "#B14D67"), height=0.66)
    ax.set_yticks(y, data.COG24_CATEGORY + "  " + data.COG_category_label, fontsize=6)
    ax.set_xticks([-5, -3, -1, 0, 1, 2, 3], ["32×", "8×", "2×", "1×", "2×", "4×", "8×"])
    ax.axvline(0, color="#737373", linewidth=0.6)
    ax.set_xlabel("← Genome background     Fold enrichment     HGT →", fontsize=8)
    ax.set_title("COG enrichment of HGT-linked CDS", loc="left", fontsize=10)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-5.65, 3.65)
    for row in np.flatnonzero(data.hgt_category_assignments.eq(0)):
        ax.text(-5.25, row, "0 HGT CDS", color="white", va="center", fontsize=5.5)


def plot_network(ax):
    nodes = pd.read_csv(data_dir / "nodes.csv", dtype={"secondary_cluster": str}).set_index("secondary_cluster")
    edges = pd.read_csv(data_dir / "union_edges.csv", dtype={"species_1": str, "species_2": str})
    edges = edges[edges.phylum_1.eq(edges.phylum_2)]
    support = edges.n_cohorts_detected.eq(1)
    assert (len(edges), int(support.sum())) == (314, 180)
    xy = nodes[["x", "y"]] - (nodes[["x", "y"]].min() + nodes[["x", "y"]].max()) / 2
    for mask, label, style in ((support, "1 cohort", "--"), (~support, "≥2 cohorts", "-")):
        selected = edges.loc[mask]
        segments = np.stack((xy.loc[selected.species_1].to_numpy(),
                             xy.loc[selected.species_2].to_numpy()), axis=1)
        colors = selected.phylum_1.map(PHYLUM_COLORS)
        ax.add_collection(LineCollection(segments, colors=colors, linewidths=0.75,
                                         alpha=0.36, linestyles=style, label=f"{label} (n={len(selected)})"))
    connected = nodes.union_degree.gt(0)
    for mask, opacity, border in ((~connected, 0.5, "none"), (connected, 0.96, "#202629")):
        selected = nodes.loc[mask]
        pos = xy.loc[mask]
        ax.scatter(pos.x, pos.y, s=9 + 1.4 * np.sqrt(selected.union_degree),
                   c=selected.Phylum.map(PHYLUM_COLORS), edgecolors=border,
                   linewidths=0.38, alpha=opacity, zorder=3)
    label_positions = {"Bacteroidota": (-5.7, 1.7), "Bacillota": (-0.8, 5.2),
                       "Actinomycetota": (4, 1.65), "Pseudomonadota": (1.7, -4.1)}
    for node, row in nodes.loc[nodes.label_hub].iterrows():
        if row.Phylum in label_positions:
            ax.annotate(row.representative_Jay_Species, xy.loc[node],
                        xytext=label_positions[row.Phylum], fontsize=7.6, fontstyle="italic",
                        arrowprops={"arrowstyle": "-", "color": "#666666", "lw": 0.45})
    ax.set(xlim=(-6.1, 6.1), ylim=(-5.45, 5.8), aspect="equal")
    ax.axis("off")
    ax.legend(loc="lower right", frameon=False, fontsize=7)


if __name__ == "__main__":
    fig = plt.figure(figsize=(297 / 25.4, 210 / 25.4))
    tree = fig.add_axes((0.035, 0.08, 0.43, 0.82))
    cog = fig.add_axes((0.69, 0.54, 0.28, 0.40))
    network = fig.add_axes((0.50, 0.03, 0.48, 0.42))
    draw_phylogeny(tree)
    plot_cog(cog)
    plot_network(network)
    for text, x, y in (("a", 0.025, 0.976), ("b", 0.515, 0.976), ("c", 0.515, 0.472)):
        fig.text(x, y, text, fontsize=12, fontweight="bold")
    marks = [Line2D([], [], lw=3, color=RINGS["HGT_within"], label="Within-person HGT"),
             Line2D([], [], lw=3, color=RINGS["plasmid"], label="Circular plasmid")]
    fig.legend(handles=marks, frameon=False, loc="lower left", bbox_to_anchor=(0.03, 0.005), ncol=2, fontsize=8)
    fig.savefig(output, facecolor="white")

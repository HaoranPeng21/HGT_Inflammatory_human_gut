#!/usr/bin/env python3
"""Draw Extended Data Figure 3, cohort-specific HGT networks from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended03"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "extended03.pdf"
matplotlib.rcParams.update({"pdf.fonttype": 42})

COHORTS = (("DAG3", "DAG3", 246), ("RISEUP", "1000IBD", 75), ("US", "US", 199))
LABEL_POSITIONS = {
    "Bacteroidota": (-5.6, 1.8), "Bacillota": (-0.6, 5.15),
    "Actinomycetota": (2.1, 2.45), "Pseudomonadota": (2.0, -4.25),
}


def draw_network(ax, nodes, cohort, label, expected):
    edges = pd.read_csv(data_dir / f"{cohort}_edges.csv",
                        dtype={"species_1": str, "species_2": str})
    assert len(edges) == expected
    coords = nodes[["x", "y"]]
    seg = np.stack((coords.loc[edges.species_1].to_numpy(),
                    coords.loc[edges.species_2].to_numpy()), axis=1)
    colors = nodes.phylum_color.loc[edges.species_1].to_numpy()
    colors[edges.phylum_1.ne(edges.phylum_2)] = "#C7C7C7"
    ax.add_collection(LineCollection(seg, colors=colors, linewidths=0.75, alpha=0.5))

    present = nodes[f"present_{cohort}"]
    connected = nodes[f"connected_{cohort}"]
    ax.scatter(nodes.x, nodes.y, c=nodes.phylum_color, s=6, linewidths=0, alpha=0.18)
    ax.scatter(nodes.x[present], nodes.y[present], c=nodes.phylum_color[present],
               s=9, linewidths=0, alpha=0.8)
    ax.scatter(nodes.x[connected], nodes.y[connected], c=nodes.phylum_color[connected],
               edgecolors="#222222", s=12, linewidths=0.4)
    highlights = nodes.loc[nodes[f"phylum_degree_rank_{cohort}"].eq(1)]
    assert len(highlights) == 4
    for row in highlights.itertuples():
        ax.scatter(row.x, row.y, c=row.phylum_color, s=32, edgecolors="#222222", linewidths=1, zorder=4)
        x, y = LABEL_POSITIONS.get(row.Phylum, (row.x, row.y + 0.8))
        name = row.representative_Jay_Species.replace(" ", "\n", 1)
        ax.annotate(name, (row.x, row.y), xytext=(x, y), fontsize=8, fontstyle="italic",
                    arrowprops={"arrowstyle": "-", "lw": 0.55, "color": "#566471"}, zorder=5)
    ax.set(xlim=(-6.1, 6.1), ylim=(-5.7, 6.05), aspect="equal")
    ax.set_title(f"{label}\n{present.sum()} sp. · {connected.sum()} conn. · {expected} edges", fontsize=10)
    ax.axis("off")


if __name__ == "__main__":
    nodes = pd.read_csv(data_dir / "nodes.csv", dtype={"secondary_cluster": str}).set_index("secondary_cluster")
    xy = nodes[["x", "y"]]
    nodes[["x", "y"]] = xy - (xy.min() + xy.max()) / 2
    fig, axes = plt.subplots(1, 3, figsize=(297 / 25.4, 210 / 25.4))
    for ax, (cohort, label, expected) in zip(axes, COHORTS):
        draw_network(ax, nodes, cohort, label, expected)
    handles = [
        Line2D([], [], ls="", marker="o", markerfacecolor=color, markeredgecolor="#222222", label=phylum)
        for phylum, color in nodes[["Phylum", "phylum_color"]].drop_duplicates().itertuples(index=False)
    ]
    handles.append(Line2D([], [], ls="", marker="o", markerfacecolor="white",
                          markeredgecolor="#222222", label="Top degree / phylum"))
    fig.legend(handles=handles, frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.14))
    fig.subplots_adjust(left=0.04, right=0.98, top=0.89, bottom=0.26, wspace=0.10)
    fig.savefig(output, facecolor="white")

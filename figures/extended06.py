#!/usr/bin/env python3
"""Draw Extended Data Figure 6, HGT-linked cluster counts by pangenome partition from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended06"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "extended06.pdf"
matplotlib.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.65})

SOURCE = data_dir / "partition_counts.tsv"


INK = "#222B31"
MUTED = "#68737A"
GRID = "#E2E7E9"
COLORS = {"Core (>90%)": "#43AFC4", "Shell (10–90%)": "#D9A035", "Cloud (<10%)": "#79B99B"}
ORDER = [
    "Escherichia coli (66_5)",
    "Bacteroides uniformis (48_2)",
    "Parabacteroides distasonis (45_1)",
    "Bacteroides fragilis (32_1)",
    "Bifidobacterium adolescentis (335_1)",
    "Bifidobacterium longum (338_1)",
    "Eggerthella lenta (326_1)",
    "Bifidobacterium pseudocatenulatum (334_1)",
]
SHORT = {
    "Escherichia coli (66_5)": "E. coli (66_5)",
    "Bacteroides uniformis (48_2)": "B. uniformis (48_2)",
    "Parabacteroides distasonis (45_1)": "P. distasonis (45_1)",
    "Bacteroides fragilis (32_1)": "B. fragilis (32_1)",
    "Bifidobacterium adolescentis (335_1)": "B. adolescentis (335_1)",
    "Bifidobacterium longum (338_1)": "B. longum (338_1)",
    "Eggerthella lenta (326_1)": "E. lenta (326_1)",
    "Bifidobacterium pseudocatenulatum (334_1)": "B. pseudocat. (334_1)",
}


def main():
    data = pd.read_csv(SOURCE, sep="\t")
    data = data.rename(columns={"species_label.x": "species_label"})
    y = np.arange(len(ORDER))[::-1]
    fig, axes = plt.subplots(1, 3, figsize=(11.69, 4.85), sharey=True)
    partitions = ["Core (>90%)", "Shell (10–90%)", "Cloud (<10%)"]
    xlims = {"Core (>90%)": 20, "Shell (10–90%)": 1500, "Cloud (<10%)": 8200}

    for j, (ax, part) in enumerate(zip(axes, partitions)):
        d = data.loc[data.pangenome_partition.eq(part)].set_index("species_label").loc[ORDER].reset_index()
        ax.barh(y, d.hgt_genes, height=0.56, color=COLORS[part], alpha=0.88)
        for yy, row in zip(y, d.itertuples(index=False)):
            sig = "" if pd.isna(row.significance) or str(row.significance) == '""' else f" {row.significance}"
            label = f"{int(row.hgt_genes):,}/{int(row.total_genes):,} ({row.hgt_percent_within_partition:.2g}%){sig}"
            ax.text(float(row.hgt_genes) + xlims[part] * 0.012, yy, label,
                    fontsize=8, color=INK, va="center")
        ax.set_xlim(0, xlims[part])
        ax.set_ylim(-0.6, 7.6)
        ax.set_title(part, fontsize=10, fontweight="bold", color=COLORS[part], pad=7)
        ax.set_xlabel("HGT-linked cluster count", fontsize=8.5)
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", color=GRID, lw=0.55)
        ax.tick_params(labelsize=8, length=2.5, width=0.6)
        ax.set_axisbelow(True)
        if j == 0:
            ax.set_yticks(y, [SHORT[s] for s in ORDER], fontsize=8)
        else:
            ax.tick_params(axis="y", labelleft=False)

    fig.suptitle("HGT-linked gene clusters across core, shell and cloud pangenome partitions",
                 fontsize=12, fontweight="bold", color=INK, x=0.12, ha="left", y=0.965)
    fig.text(0.12, 0.905,
             "Labels report HGT-linked/total retained-pangenome clusters; partitions use skani-0.9999-deduplicated genomes.",
             fontsize=8, color=MUTED, ha="left")
    fig.subplots_adjust(left=0.17, right=0.975, top=0.80, bottom=0.16, wspace=0.35)
    fig.savefig(output, facecolor="white")
    plt.close(fig)
    print(output)


if __name__ == "__main__":
    main()

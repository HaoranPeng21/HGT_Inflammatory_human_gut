#!/usr/bin/env python3
"""Pangenome associations and species abundance."""
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

data = Path(os.getenv("HGT_DATA_DIR", "data")) / "figure07"
out = Path(os.getenv("HGT_OUTPUT_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)

species = [
    "Escherichia coli (66_5)", "Bacteroides uniformis (48_2)",
    "Parabacteroides distasonis (45_1)", "Bacteroides fragilis (32_1)",
    "Bifidobacterium adolescentis (335_1)", "Bifidobacterium longum (338_1)",
    "Eggerthella lenta (326_1)", "Bifidobacterium pseudocatenulatum (334_1)",
]
short = ["E. coli", "B. uniformis", "P. distasonis", "B. fragilis",
         "B. adolescentis", "B. longum", "E. lenta", "B. pseudocatenulatum"]
y = np.arange(len(species))
colors = {"IBD enriched": "#C9557E", "Health enriched": "#42AFC5"}
classes = {"Non-significant": "#98A2A7", "Health-associated": "#42AFC5", "Crohn-associated": "#C9557E"}

fig = plt.figure(figsize=(13, 9), layout="constrained")
outer = fig.add_gridspec(2, 1, height_ratios=(0.85, 1))
top = outer[0].subgridspec(1, 3)
bottom = outer[1].subgridspec(1, 4, width_ratios=(1.65, 1, 1, 1))

bars = pd.read_table(data / "Figure_1A_horizontal_bar_source_data.tsv")
bars.association_class = bars.association_class.replace({"IBD-associated": "Crohn-associated"})
for j, (name, color) in enumerate(classes.items()):
    ax = fig.add_subplot(top[j])
    subset = bars.loc[bars.association_class.eq(name)].set_index("species_label").loc[species]
    ax.barh(y, subset.hgt_percent, color=color, height=0.56)
    for k, row in enumerate(subset.itertuples()):
        count = f"{row.hgt_genes:,}"
        sig = "" if pd.isna(row.significance) else f" {row.significance}"
        ax.text(row.hgt_percent + 0.8, k, f"{row.hgt_percent:.1f}% · {count}{sig}",
                va="center", fontsize=7)
    ax.set(title=name, xlabel="HGT-linked fraction (%)", xlim=(0, 76),
           yticks=y, yticklabels=short if j == 0 else [])
    ax.invert_yaxis()
    if j == 0:
        ax.text(-0.15, 1.05, "a", transform=ax.transAxes, fontweight="bold")

ax = fig.add_subplot(bottom[0])
effects = pd.read_table(data / "Figure_source_data_cohort_effects.tsv")
effects["species_label"] = effects.species + " (" + effects.cluster + ")"
meta = pd.read_table(data / "Figure_source_data_two_cohort_meta.tsv").set_index("species_label").loc[species]
for cohort, offset, marker in (("1000IBD", -0.15, "o"), ("Nielsen", 0.15, "^")):
    sub = effects.loc[effects.cohort.eq(cohort)].set_index("species_label").loc[species]
    for k, row in enumerate(sub.itertuples()):
        color = "#C9557E" if row.effect > 0 else "#42AFC5"
        if not row.significant:
            color = "0.55"
        ax.errorbar(row.effect, k + offset, xerr=[[row.effect - row.lower],
                                                 [row.upper - row.effect]],
                    fmt=marker, markersize=4, color=color, linewidth=1)
    ax.plot([], [], marker=marker, ls="", color="0.45", label=cohort)
for k, row in enumerate(meta.itertuples()):
    p = f"{row.pvalue:.1e}" if row.pvalue < 0.001 else f"{row.pvalue:.3f}".lstrip("0")
    ax.text(2.0, k, f"meta P={p}", fontsize=7, va="center")
ax.set(title="b  Species abundance", xlabel="CLR effect (Crohn − healthy)", yticks=y,
       yticklabels=short, xlim=(-1.5, 3.65))
ax.invert_yaxis()
ax.axvline(0, color="0.6", linewidth=0.6)
ax.legend(frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=2, fontsize=8)

points = pd.read_table(data / "Figure_source_data_all_COGs.tsv")
top_genes = pd.read_table(data / "Table_top20_HGT_overlap_genes.tsv")
cutoffs = pd.read_table(data / "Figure_source_data_cutoffs.tsv")
targets = ["Bacteroides_fragilis__32_1", "Bacteroides_uniformis__48_2",
           "Bifidobacterium_adolescentis__335_1"]
for j, target in enumerate(targets):
    ax = fig.add_subplot(bottom[j + 1])
    z = points.loc[points.species.eq(target)]
    point_colors = z.direction.map(colors).where(z.is_fdr05, "#D2D7D9")
    for marker, mask in (("o", ~z.is_hgt_overlap), ("D", z.is_hgt_overlap)):
        ax.scatter(z.beta[mask], z.log10p[mask], s=5 if marker == "o" else 10,
                   marker=marker, c=point_colors[mask], linewidths=0, alpha=0.55, rasterized=True)
    genes = top_genes.loc[top_genes.species.eq(target) & top_genes["rank"].le(12), "gene"]
    top = z.loc[z.gene.isin(genes)]
    assert len(top) == 12
    ax.scatter(top.beta, top.log10p, s=22, marker="D", c=top.direction.map(colors),
               linewidths=0.35, edgecolors="0.25")
    for row in cutoffs.loc[cutoffs.species.eq(target)].itertuples():
        ax.axhline(row.log10p, color="0.55", ls="--" if row.cutoff == "Top 50" else ":", lw=0.7)
    ax.axvline(0, color="0.6", linewidth=0.6)
    ax.set(title=["c  B. fragilis", "B. uniformis", "B. adolescentis"][j],
           xlabel="Gene-family effect", ylabel="−log₁₀ LRT P" if j == 0 else "",
           xlim=(-8, 10))
    if j == 2:
        ax.legend(handles=[
            Line2D([], [], marker="o", ls="", color=colors["IBD enriched"], label="Crohn-associated"),
            Line2D([], [], marker="o", ls="", color=colors["Health enriched"], label="Health-associated"),
            Line2D([], [], marker="D", ls="", color="0.35", label="HGT-linked"),
        ], frameon=False, fontsize=7)

fig.savefig(out / "figure07.pdf", dpi=300)

#!/usr/bin/env python3
"""HGT rates, plasmids and a phage-derived element."""
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

data = Path(os.getenv("HGT_DATA_DIR", "data")) / "figure05"
out = Path(os.getenv("HGT_OUTPUT_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)

healthy, crohn = "#45AFC4", "#C9557E"
gene_colors = {
    "Replication": "#3E8F7F", "Mobilization": "#4E79A7",
    "Conjugation": "#D79A2B", "Accessory / membrane": "#98A2A7",
}
rng = np.random.default_rng(5100)
fig, axes = plt.subplots(3, 3, figsize=(12, 9), layout="constrained")
a, b, c, d, e, f, g, h, i = axes.ravel()


def boxplot(ax, groups, labels, positions=None):
    if positions is None:
        positions = range(1, len(groups) + 1)
    plot = ax.boxplot(groups, positions=positions, tick_labels=labels,
                      patch_artist=True, showfliers=False)
    for pos, values, box, color in zip(positions, groups, plot["boxes"],
                                      (healthy, crohn) * (len(groups) // 2)):
        box.set_facecolor(color)
        box.set_alpha(0.55)
        ax.scatter(rng.normal(pos, 0.045, len(values)), values, s=4,
                   color=color, alpha=0.35, linewidths=0)


rates = pd.read_csv(data / "panel_A_within_by_type_plot_data.csv")
tests = pd.read_csv(data / "panel_A_within_directional_permutation_statistics.csv").set_index("Type")
for ax, mechanism in zip((a, b, c), ("Plasmid", "Phage", "Chromosomal")):
    paired = rates[rates.Type.eq(mechanism)].pivot(
        index="Species_Pair", columns="mode", values="median_HGT_rate"
    )[["within_Health", "within_IBD"]].dropna()
    assert len(paired) == 185
    ax.plot([1, 2], paired.to_numpy().T, lw=0.35, color="0.84")
    boxplot(ax, [paired.within_Health, paired.within_IBD], ["Healthy", "Crohn"])
    ax.set(title=mechanism if mechanism != "Chromosomal" else "Chromosomal residual",
           ylabel="Median HGT rate", ylim=(-0.02, 1.09))
    ax.text(0.5, 0.95, f"Permutation P={tests.loc[mechanism, 'p']:.3f}",
            transform=ax.transAxes, ha="center", va="top")

pairs = pd.read_csv(data / "panel_B_phylogeny_health_IBD_plot_data.csv")
pairs = pairs.loc[pairs.Type.eq("Plasmid")]
d.vlines(pairs.Average_Distance, pairs.within_Health, pairs.within_IBD, lw=0.45, color="0.8")
d.scatter(pairs.Average_Distance, pairs.within_Health, s=8, color=healthy, label="Healthy")
d.scatter(pairs.Average_Distance, pairs.within_IBD, s=8, color=crohn, label="Crohn")
d.set(title="Long-distance plasmid-linked HGT", xlabel="Species-pair phylogenetic distance",
      ylabel="Median HGT rate")
d.legend(frameon=False, fontsize=8)

plasmids = pd.read_csv(data / "panel_B_circular_plasmid_representatives.csv")
plasmid_genes = pd.read_csv(data / "panel_B_circular_plasmid_gene_annotations.csv")
e.set_title("Circular plasmids")
e.set_axis_off()
for slot, rep in enumerate(plasmids.itertuples(index=False)):
    ax = e.inset_axes((slot * 0.5, 0.15, 0.48, 0.76), projection="polar")
    genes = plasmid_genes.loc[plasmid_genes.locus_id.eq(rep.rep_label)]
    for gene_class, group in genes.groupby("class"):
        ax.bar(2 * np.pi * group.start / rep.length, 0.23,
               width=2 * np.pi * (group.end - group.start + 1) / rep.length,
               bottom=0.75, align="edge", color=gene_colors.get(gene_class, "0.6"))
    ax.text(0.5, 0.5, f"{rep.length:,} bp\nn={rep.n_members}",
            transform=ax.transAxes, ha="center", va="center", fontsize=8)
    ax.set_axis_off()
e.legend(handles=[Patch(color=color, label=key) for key, color in gene_colors.items()],
         loc="lower center", ncol=2, frameon=False, fontsize=7)

depth = pd.read_csv(data / "panel_B_module_depth_plot_data.csv")
depth_test = pd.read_csv(data / "panel_B_module_depth_statistics.csv").set_index("module")
modules = ["Module A", "Module B"]
groups = [depth.loc[depth.module.eq(module) & depth.Cohort.eq(cohort), "contig_depth"]
          for module in modules for cohort in ("DAG3", "RISEUP")]
boxplot(f, groups, ["Healthy", "Crohn"] * 2, [1, 2, 4, 5])
f.set(title="Plasmid copy number", ylabel="Contig depth", yscale="log")
for x, module in zip((1.5, 4.5), modules):
    row = depth_test.loc[module]
    f.text(x, 0.95, f"{module}\nP={row.p_wilcox:.2g}", ha="center", va="top",
           transform=f.get_xaxis_transform(), fontsize=8)

fragments = pd.read_csv(data / "panel_C_phage_fragment_length_phylogeny_by_cohort.csv")
fragments = fragments.loc[fragments.Cohort.eq("IBD")]
g.scatter(fragments.phylogenetic_distance, fragments.fragment_length_kb, s=8,
          color=crohn, alpha=0.4)
ref = fragments.loc[np.isclose(fragments.fragment_length_kb, 118.076, atol=0.0005)]
g.scatter(ref.phylogenetic_distance, ref.fragment_length_kb, marker="D", color="#D79A2B")
g.set(title="Phage-associated HGT", xlabel="Species-pair phylogenetic distance",
      ylabel="Transferred fragment length (kb)")

cds = pd.read_csv(data / "panel_C_118kb_phold_gene_annotations.csv")
regions = ((0, 33.944, "Phage block 1", "#DDEAF2"), (33.944, 46.013, "Cassette", "#F5E3B7"),
           (46.013, 118.076, "Phage block 2", "#DDEAF2"))
for start, end, label, color in regions:
    h.axvspan(start, end, ymin=0.28, ymax=0.78, color=color)
    h.text((start + end) / 2, 0.2, label, ha="center", fontsize=8)
for row in cds.itertuples(index=False):
    left, right = sorted((row.start / 1000, row.end / 1000))
    x0, x1 = (left, right) if row.strand == "+" else (right, left)
    h.arrow(x0, 0.54, x1 - x0, 0, width=0.05, head_width=0.14,
            head_length=min((right - left) * 0.35, 0.4), length_includes_head=True,
            color="#2C5579", linewidth=0)
h.set(title="118.1-kb composite element", xlabel="Position (kb)", xlim=(0, 118.1), ylim=(0, 1))
h.set_yticks([])

abundance = pd.read_csv(data / "118kb_composite_sample_abundance.tsv", sep="\t")
abundance = abundance.loc[abundance.detected_70]
groups = [abundance.loc[abundance.group.eq(group), "composite_RPKM"] for group in ("Healthy", "IBD")]
boxplot(i, groups, [f"{label}\nn={len(values)}" for label, values in zip(("Healthy", "Crohn"), groups)])
i.set(title="Element abundance among carriers", ylabel="Composite-element RPKM", yscale="log")
i.text(0.5, 0.96, "P=7.5×10⁻⁸", transform=i.transAxes, ha="center", va="top")

for label, ax in zip("abcdefghi", axes.ravel()):
    ax.text(-0.08, 1.04, label, transform=ax.transAxes, fontweight="bold")
fig.savefig(out / "figure05.pdf")

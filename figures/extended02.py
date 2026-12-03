#!/usr/bin/env python3
"""Draw Extended Data Figure 2, household strain transmission and HGT."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

data = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended02"
out = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)

st = pd.read_table(data / "Table_S6_ST_downsampling_iterations.tsv")
hgt = pd.read_table(data / "Table_S3_downsampling_iterations.tsv")
hgt = hgt[hgt.analysis.eq("species_pair_ST_associated_HGT_occurrence")]
composition = pd.read_table(data / "Table_S7_HGT_composition_summary.tsv")
effects = pd.read_table(data / "Table_1_headline_results.tsv").set_index("outcome")

fig, axes = plt.subplots(2, 2, figsize=(11, 6), layout="constrained")
fig.suptitle("Household strain transmission and HGT (44 individuals in 21 households)")
groups = ["Within family", "Between families"]
colors = ["#AE3C6A", "#177B91"]
for ax, rates, title, xlabel in [
    (axes[0, 0], st[["within_rate", "between_rate"]], "a   Strain transmission (ST)",
     "Directional exposures with ANI ≥99.5% (%)"),
    (axes[0, 1], hgt[["within_raw_rate", "between_raw_rate"]], "ST-associated HGT",
     "Positive person dyad × species-pair cells (%)"),
]:
    lo, median, hi = rates.quantile([0.025, 0.5, 0.975]).to_numpy() * 100
    ax.barh(groups, median, xerr=[median - lo, hi - median], height=0.48,
            color=colors, capsize=3)
    for group, value, upper in zip(groups, median, hi):
        ax.annotate(f"{value:.2f}%", (upper, group), xytext=(5, 0),
                    textcoords="offset points", va="center")
    ax.invert_yaxis()
    ax.set(title=title, xlabel=xlabel, xlim=(0, max(hi) * 1.24))

ax = axes[1, 0]
shares = composition.pivot(index="group", columns="category", values="median")
left = np.zeros(2)
for category, label, color in [
    ("Specific-ST-associated", "ST-associated", colors[0]),
    ("Confirmed non-ST", "Confirmed non-ST", "#647480"),
    ("ANI-unknown", "ANI unavailable", "#DBE1E5"),
]:
    values = shares.loc[["within", "between"], category].to_numpy() * 100
    ax.barh(groups, values, left=left, height=0.48, label=label, color=color)
    for group, value, start in zip(groups, values, left):
        ax.annotate(f"{value:.1f}%", (start + value / 2, group),
                    xytext=(0, -14 if value < 10 else 0), textcoords="offset points",
                    ha="center", va="center", fontsize=8,
                    color="black" if value < 10 or category == "ANI-unknown" else "white")
    left += values
ax.invert_yaxis()
ax.set(title="b   HGT composition", xlim=(0, 100), xlabel="HGT-positive genome pairs (%)")
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, fontsize=8)

ax = axes[1, 1]
labels = {
    "Strain transmission (ANI >=99.5%)": "Strain transmission",
    "Overall HGT occurrence": "Overall HGT",
    "Specific-ST-associated HGT occurrence": "ST-associated HGT",
    "Specific-ST share among ANI-classifiable HGT": "ST share of classifiable HGT",
    "Strict ANI-classifiable non-ST HGT occurrence": "Classifiable non-ST",
}
for outcome, label in labels.items():
    row = effects.loc[outcome]
    median, lo, hi = row[["downsampling_median_effect", "downsampling_q025", "downsampling_q975"]]
    ax.errorbar(median, label, xerr=[[median - lo], [hi - median]], fmt="o",
                color=colors[0], capsize=3)
    ax.annotate(f"P = {row.full_permutation_p_two_sided:.2g}", (hi, label), xytext=(5, 0),
                textcoords="offset points", va="center", fontsize=8)
ax.axvline(1, color="grey", linestyle="--")
ax.invert_yaxis()
ax.set_xscale("log", base=2)
ax.set_xticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
ax.set(title="c   Within-family effects", xlim=(0.5, 13), xlabel="Rate ratio (ST) or odds ratio (HGT)")
fig.savefig(out / "extended02.pdf")

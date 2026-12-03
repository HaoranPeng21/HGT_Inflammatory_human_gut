#!/usr/bin/env python3
"""Draw Extended Data Figure 2, household strain transmission and HGT from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended02"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "extended02.pdf"


WIDTH, HEIGHT = 297, 210
INK = "#222B31"
MUTED = "#566471"
GRID = "#DCE2E7"
WITHIN = "#AE3C6A"
BETWEEN = "#177B91"
NON_ST = "#647480"
UNKNOWN = "#DBE1E5"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 9,
    "pdf.fonttype": 42,
    "axes.linewidth": 0.6,
    "text.color": INK,
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
})


def axes(fig, x, y, width, height):
    return fig.add_axes((x / WIDTH, y / HEIGHT, width / WIDTH, height / HEIGHT))


def figure_text(fig, x, y, label, **kwargs):
    return fig.text(x / WIDTH, y / HEIGHT, label, va="center", **kwargs)


def panel_title(fig, x, y, letter, title):
    figure_text(fig, x, y, letter, fontsize=12, fontweight="bold")
    figure_text(fig, x + 6, y, title, fontsize=11, fontweight="bold")


def style_axis(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", color=GRID, linewidth=0.55)
    ax.set_axisbelow(True)
    ax.tick_params(axis="x", length=2.5, pad=2)
    ax.tick_params(axis="y", length=0, pad=3)


def plot_rates(ax, data, title, xlabel, xmax, ticks):
    for y, column, color in [(1, "within", WITHIN), (0, "between", BETWEEN)]:
        lo, median, hi = data[column].quantile([0.025, 0.5, 0.975]) * 100
        ax.barh(y, median, height=0.48, color=color)
        ax.errorbar(median, y, xerr=[[median - lo], [hi - median]], fmt="none",
                    ecolor=INK, elinewidth=0.8, capsize=2, zorder=3)
        ax.annotate(f"{median:.2f}%", (hi, y), xytext=(3.5, 0), textcoords="offset points",
                    va="center", color=color, fontweight="bold")
    ax.set(ylim=(-0.48, 1.48), xlim=(0, xmax), xticks=ticks, xlabel=xlabel)
    ax.set_yticks([1, 0], ["Within family", "Between families"])
    ax.set_title(title, fontsize=10, fontweight="bold", loc="left", pad=5)
    style_axis(ax)


def plot_composition(ax, summary):
    categories = [
        ("Specific-ST-associated", "ST-associated", WITHIN, "white"),
        ("Confirmed non-ST", "Confirmed non-ST", NON_ST, "white"),
        ("ANI-unknown", "ANI unavailable", UNKNOWN, INK),
    ]
    for y, group in [(1, "within"), (0, "between")]:
        left = 0
        for key, _, color, label_color in categories:
            value = 100 * summary.loc[(group, key), "median"]
            ax.barh(y, value, left=left, height=0.42, color=color, edgecolor="white",
                    linewidth=0.5)
            label = f"{value:.1f}%"
            if value < 10:
                ax.annotate(label, (left + value / 2, y + 0.21), xytext=(0, 3),
                            textcoords="offset points", ha="center", va="bottom",
                            color=color, fontsize=9, fontweight="bold")
            else:
                ax.text(left + value / 2, y, label, ha="center", va="center",
                        color=label_color, fontsize=9, fontweight="bold")
            left += value
    ax.set(xlim=(0, 100), ylim=(-0.41, 1.47), xticks=[0, 25, 50, 75, 100],
           xlabel="HGT-positive genome pairs (%)")
    ax.set_yticks([1, 0], ["Within family", "Between families"])
    style_axis(ax)
    ax.legend(handles=[Patch(facecolor=color, label=label) for _, label, color, _ in categories],
              loc="upper left", bbox_to_anchor=(-0.29, -0.30), frameon=False, ncol=3,
              fontsize=9, borderaxespad=0, handlelength=1, handletextpad=0.35,
              columnspacing=0.8)


def plot_effects(ax, headline):
    rows = [
        ("Strain transmission", "Strain transmission (ANI >=99.5%)", WITHIN, "D"),
        ("Overall HGT", "Overall HGT occurrence", "#325F82", "o"),
        ("ST-associated HGT", "Specific-ST-associated HGT occurrence", WITHIN, "o"),
        ("ST share of classifiable HGT", "Specific-ST share among ANI-classifiable HGT", WITHIN, "o"),
        ("Classifiable non-ST", "Strict ANI-classifiable non-ST HGT occurrence", NON_ST, "o"),
    ]
    for y, (_, key, color, marker) in zip(range(4, -1, -1), rows):
        row = headline.loc[key]
        median = row.downsampling_median_effect
        lo = row.downsampling_q025
        hi = row.downsampling_q975
        p = row.full_permutation_p_two_sided
        ax.errorbar(median, y, xerr=[[median - lo], [hi - median]], fmt=marker,
                    color=color, markersize=4.5, markeredgecolor="white", markeredgewidth=0.45,
                    elinewidth=1.35, capsize=2, zorder=3)
        p_label = f"{p:.4f}" if p < 0.001 else f"{p:.2f}"
        ax.annotate(f"P = {p_label}", (max(hi, 1), y), xytext=(5, 0),
                    textcoords="offset points", va="center", fontsize=9)
    ax.axvline(1, color=MUTED, linestyle=(0, (3, 3)), linewidth=0.8)
    ax.set_xscale("log", base=2)
    ax.set(xlim=(0.5, 8), ylim=(-0.55, 4.55), xlabel="Effect ratio (log scale)")
    ax.set_xticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"])
    ax.set_yticks(range(4, -1, -1), [row[0] for row in rows])
    style_axis(ax)


def build(output):
    headline = pd.read_table(data_dir / "Table_1_headline_results.tsv").set_index("outcome")
    st_draws = pd.read_table(data_dir / "Table_S6_ST_downsampling_iterations.tsv")
    hgt_draws = pd.read_table(data_dir / "Table_S3_downsampling_iterations.tsv")
    hgt_rates = hgt_draws.loc[
        hgt_draws.analysis.eq("species_pair_ST_associated_HGT_occurrence"),
        ["within_raw_rate", "between_raw_rate"],
    ]
    composition = pd.read_table(data_dir / "Table_S7_HGT_composition_summary.tsv")

    fig = plt.figure(figsize=(WIDTH / 25.4, HEIGHT / 25.4), facecolor="white")
    figure_text(fig, 21, 181, "Household strain transmission and between-person HGT",
                fontsize=12, fontweight="bold")
    figure_text(fig, 21, 175, "44 individuals in 21 households", color=MUTED)

    panel_title(fig, 21, 161, "a", "Absolute rates within and between families")
    plot_rates(axes(fig, 50, 117, 88, 34),
               st_draws.rename(columns={"within_rate": "within", "between_rate": "between"}),
               "Strain transmission (ST)", "Directional exposures with ANI ≥99.5% (%)",
               29, [0, 5, 10, 15, 20, 25])
    plot_rates(axes(fig, 187, 117, 85, 34),
               hgt_rates.rename(columns={"within_raw_rate": "within", "between_raw_rate": "between"}),
               "ST-associated HGT", "Person dyad × species-pair cells positive (%)",
               1.12, [0, 0.25, 0.50, 0.75, 1.00])

    panel_title(fig, 21, 96, "b", "Composition of observed HGT")
    plot_composition(axes(fig, 50, 49, 88, 36), composition.set_index(["group", "category"]))

    panel_title(fig, 158, 96, "c", "Within- versus between-family effects")
    figure_text(fig, 158, 90, "RR for strain transmission, OR for HGT outcomes.", color=MUTED)
    figure_text(fig, 158, 85, "Ratios above 1 indicate enrichment within families.", color=MUTED)
    plot_effects(axes(fig, 203, 47, 64, 34), headline)

    fig.savefig(output, metadata={"Title": "Extended Data Figure 2"})
    plt.close(fig)


if __name__ == "__main__":
    build(output)

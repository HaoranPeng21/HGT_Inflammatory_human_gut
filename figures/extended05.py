#!/usr/bin/env python3
"""Draw Extended Data Figure 5, the complete 32-COG permutation screen from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended05"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "extended05.pdf"
matplotlib.rcParams.update({"font.size": 9, "pdf.fonttype": 42, "axes.linewidth": 0.75})

DATA = data_dir / "supplement_all_32_COG_permutation.csv"


A3_WIDTH_IN = 297 / 25.4
A3_HEIGHT_IN = 420 / 25.4

INK = "#26343A"
MUTED = "#64737A"
GRID = "#E1E6E8"
ROW_BAND = "#F6F8F8"
STEM = "#CCD3D6"
THRESHOLD = "#6E777B"
C_COLOUR = "#4DBBD5"  # NPG category C
H_COLOUR = "#00A087"  # NPG category H
OTHER = "#858585"
SPARSE = "#BDBDBD"


def as_bool(series: pd.Series) -> pd.Series:
    if series.dtype == bool:
        return series
    return series.astype(str).str.lower().eq("true")


def fmt_p(value: float) -> str:
    if pd.isna(value):
        return "NA"
    if value < 0.001:
        return f"{value:.1e}"
    if value < 0.1:
        return f"{value:.3f}"
    return f"{value:.2f}"


def prepare_data() -> pd.DataFrame:
    data = pd.read_csv(DATA)
    data["finite_permutation"] = as_bool(data["finite_permutation"])
    data["selected_candidate"] = as_bool(data["selected_candidate"])
    data["neglog10_perm"] = np.where(
        data["finite_permutation"],
        -np.log10(data["perm_p_LRT_undirected"].astype(float)),
        0.0,
    )
    data["candidate_key"] = np.select(
        [
            data["selected_candidate"] & data["category"].eq("C"),
            data["selected_candidate"] & data["category"].eq("H"),
            data["finite_permutation"],
        ],
        ["C candidate", "H candidate", "Other finite test"],
        default="Sparse / not testable",
    )
    data["p_label"] = np.where(
        data["selected_candidate"] & data["finite_permutation"],
        data["perm_p_LRT_undirected"].map(lambda x: f"P={fmt_p(float(x))}" if pd.notna(x) else ""),
        "",
    )
    data["sort_p"] = np.where(
        data["finite_permutation"], data["perm_p_LRT_undirected"].astype(float), np.inf
    )
    data = data.sort_values(["sort_p", "cog_id"], kind="stable").reset_index(drop=True)
    data["plot_y"] = np.arange(len(data), 0, -1)
    return data


def build_figure(data: pd.DataFrame) -> None:
    fig = plt.figure(figsize=(A3_WIDTH_IN, A3_HEIGHT_IN), facecolor="white")
    ax = fig.add_axes([0.185, 0.105, 0.755, 0.790])

    # Alternating row bands make the 32-row screen easier to track without
    # introducing another data encoding.
    for i, y in enumerate(data["plot_y"]):
        if i % 2 == 1:
            ax.axhspan(y - 0.5, y + 0.5, color=ROW_BAND, zorder=0)

    threshold = -np.log10(0.05)
    ax.axvline(threshold, color=THRESHOLD, linestyle=(0, (4, 3)), lw=0.9, zorder=1)
    ax.text(
        threshold + 0.025,
        32.32,
        "P = 0.05",
        ha="left",
        va="top",
        fontsize=9.0,
        color=THRESHOLD,
    )

    finite = data.loc[data["finite_permutation"]]
    sparse = data.loc[~data["finite_permutation"]]
    for row in finite.itertuples(index=False):
        ax.plot(
            [0, row.neglog10_perm],
            [row.plot_y, row.plot_y],
            color=STEM,
            lw=1.25,
            solid_capstyle="round",
            zorder=2,
        )

    colours = {
        "C candidate": C_COLOUR,
        "H candidate": H_COLOUR,
        "Other finite test": OTHER,
        "Sparse / not testable": SPARSE,
    }
    for key in ["Other finite test", "C candidate", "H candidate"]:
        subset = finite.loc[finite["candidate_key"].eq(key)]
        if subset.empty:
            continue
        ax.scatter(
            subset["neglog10_perm"],
            subset["plot_y"],
            s=74 if "candidate" in key else 58,
            facecolor=colours[key],
            edgecolor=INK,
            linewidth=0.75,
            zorder=4,
        )
    ax.scatter(
        sparse["neglog10_perm"],
        sparse["plot_y"],
        s=58,
        marker="x",
        color=SPARSE,
        linewidth=1.25,
        zorder=4,
    )

    for row in data.loc[data["selected_candidate"] & data["finite_permutation"]].itertuples(index=False):
        ax.text(
            row.neglog10_perm + 0.055,
            row.plot_y,
            row.p_label,
            ha="left",
            va="center",
            fontsize=9.5,
            fontweight="bold",
            color=colours[row.candidate_key],
            zorder=5,
        )

    ax.set_xlim(0, 2.55)
    ax.set_ylim(0.5, 32.5)
    ax.set_xticks(np.arange(0, 2.51, 0.5))
    ax.set_yticks(data["plot_y"], data["display_label"])
    ax.set_xlabel(r"$-\log_{10}$ empirical permutation $P$", fontsize=11, fontweight="bold", labelpad=10)
    ax.set_ylabel("")
    ax.tick_params(axis="x", labelsize=10, length=4, width=0.75, color=INK)
    ax.tick_params(axis="y", labelsize=10, length=0, pad=7)
    ax.grid(axis="x", color=GRID, lw=0.65)
    ax.set_axisbelow(True)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(INK)
    ax.spines["bottom"].set_linewidth(0.75)

    selected_ids = set(data.loc[data["selected_candidate"], "cog_id"])
    for label in ax.get_yticklabels():
        cog_id = label.get_text().split(" | ")[0]
        if cog_id in selected_ids:
            label.set_fontweight("bold")
            label.set_color(INK)
        elif cog_id in set(sparse["cog_id"]):
            label.set_color(MUTED)
        else:
            label.set_color(INK)

    handles = [
        Line2D([0], [0], marker="o", linestyle="none", markersize=8, markerfacecolor=C_COLOUR, markeredgecolor=INK, markeredgewidth=0.75, label="C candidate"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=8, markerfacecolor=H_COLOUR, markeredgecolor=INK, markeredgewidth=0.75, label="H candidate"),
        Line2D([0], [0], marker="o", linestyle="none", markersize=7, markerfacecolor=OTHER, markeredgecolor=INK, markeredgewidth=0.75, label="Other finite test"),
        Line2D([0], [0], marker="x", linestyle="none", markersize=7, color=SPARSE, markeredgewidth=1.25, label="Sparse / not testable"),
    ]
    fig.legend(
        handles=handles,
        loc="upper left",
        bbox_to_anchor=(0.185, 0.925),
        ncol=4,
        frameon=False,
        fontsize=9.5,
        handletextpad=0.55,
        columnspacing=1.7,
        borderaxespad=0,
    )

    fig.text(
        0.060,
        0.972,
        "Permutation results for the complete C/H gene family",
        ha="left",
        va="top",
        fontsize=14,
        fontweight="bold",
        color="#1E374E",
    )
    fig.text(
        0.060,
        0.946,
        "Participant-label permutation tests for all 32 COGs in energy production and conversion (C) and coenzyme transport and metabolism (H)",
        ha="left",
        va="top",
        fontsize=10,
        color=MUTED,
    )
    fig.text(
        0.060,
        0.035,
        "Points show −log₁₀ empirical permutation P; the dashed line marks P = 0.05. "
        "Sparse rows lacked a finite permutation test. Bold labels identify the initial six C/H candidates.",
        ha="left",
        va="bottom",
        fontsize=9,
        color=MUTED,
    )

    fig.savefig(output, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    results = prepare_data()
    assert len(results) == 32 and results.finite_permutation.sum() == 20
    build_figure(results)

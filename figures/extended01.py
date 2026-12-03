#!/usr/bin/env python3
"""Draw Extended Data Figure 1, HGT definition and quality checks from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, LogNorm
from matplotlib.ticker import PercentFormatter

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended01"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "extended01.pdf"
matplotlib.rcParams.update({"font.size": 8, "pdf.fonttype": 42})

RIBOSOMAL = data_dir / "ribosomal_snps.tsv"
WITHIN_BETWEEN = data_dir / "within_between_rates.csv"
PREVALENCE = data_dir / "gene_prevalence.csv"
COVERAGE = data_dir / "contig_coverage.tsv"


INK = "#202629"
MUTED = "#667078"
GRID = "#E5E9EB"
GREY = "#8F979C"
LIGHT_GREY = "#D4D9DC"
HEALTH_CYAN = "#42AFC5"
IBD_CORAL = "#C9557E"
HGT_TEAL = "#3B8F87"
AMBER = "#D79A2B"


def style_axis(ax: plt.Axes, grid_axis: str = "both") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines["left"].set_color(INK)
    ax.spines["bottom"].set_color(INK)
    if grid_axis in ("x", "both"):
        ax.grid(axis="x", color=GRID, lw=0.6)
    if grid_axis in ("y", "both"):
        ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def panel_title(ax: plt.Axes, tag: str, title: str, subtitle: str) -> None:
    ax.text(-0.08, 1.09, tag, transform=ax.transAxes, fontsize=11, fontweight="bold", va="top", color=INK)
    ax.text(0.0, 1.09, title, transform=ax.transAxes, fontsize=9, fontweight="bold", va="top", color=INK)
    ax.text(0.0, 1.015, subtitle, transform=ax.transAxes, fontsize=6.6, va="top", color=MUTED)


def main():

    rib = pd.read_csv(RIBOSOMAL, sep="\t")
    wb = pd.read_csv(WITHIN_BETWEEN)
    prevalence = pd.read_csv(PREVALENCE)
    coverage = pd.read_csv(COVERAGE, sep="\t")

    paired = wb.assign(rate=wb["HGT"] / wb["total"]).pivot(
        index="species_pair", columns="group", values="rate"
    ).dropna()
    ge10 = prevalence.loc[prevalence["total_genome_count"].ge(10)].copy()
    cov_pass = coverage.loc[
        coverage["coverage_genome1"].ge(0.2)
        & coverage["coverage_genome2"].ge(0.2),
        "n_events",
    ].sum()
    cov_total = int(coverage["n_events"].sum())

    fig, axes = plt.subplots(2, 2, figsize=(297 / 25.4, 210 / 25.4))
    fig.subplots_adjust(left=0.10, right=0.97, bottom=0.09, top=0.94, wspace=0.38, hspace=0.48)

    # a | empirical divergence distribution with a low-divergence inset
    ax = axes[0, 0]
    values = rib["snp_per_2000bp"].to_numpy(dtype=float)
    bins = np.linspace(0, np.ceil(values.max() / 25) * 25, 55)
    ax.hist(values, bins=bins, color=GREY, edgecolor="white", linewidth=0.25)
    ax.axvline(0, color=HGT_TEAL, lw=1.2)
    ax.set_xlabel("Pairwise SNPs per 2,000 bp")
    ax.set_ylabel("Cross-species comparisons")
    style_axis(ax, "y")
    minimum = float(np.nanmin(values))
    panel_title(
        ax,
        "a",
        "Cross-species ribosomal divergence",
        f"{len(values):,} comparisons; minimum={minimum:.2f} SNPs per 2 kb; none at zero",
    )
    inset = ax.inset_axes([0.55, 0.50, 0.42, 0.43])
    low_bins = np.arange(-0.5, 12.6, 1)
    inset.hist(values, bins=low_bins, color=GREY, edgecolor="white", linewidth=0.35)
    inset.axvline(0, color=HGT_TEAL, lw=1.0)
    inset.set_xlim(-0.5, 12.5)
    inset.set_xticks([0, 4, 8, 12])
    inset.set_title("0–12 SNPs", fontsize=6.8, loc="left", pad=2)
    inset.tick_params(labelsize=6.2)
    inset.spines[["top", "right"]].set_visible(False)

    # b | matched within-person and between-person rates
    ax = axes[1, 1]
    hb = ax.hexbin(
        paired["within"],
        paired["between"],
        gridsize=35,
        extent=(0, 1, 0, 1),
        mincnt=1,
        bins="log",
        cmap=LinearSegmentedColormap.from_list("density", ["#5B9FC2", "#286E9A", "#122C53"]),
        linewidths=0,
    )
    ax.plot([0, 1], [0, 1], color=INK, lw=0.8, ls="--")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.xaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.yaxis.set_major_formatter(PercentFormatter(1.0, decimals=0))
    ax.set_xlabel("Within-person HGT rate")
    ax.set_ylabel("Between-person HGT rate")
    style_axis(ax, "both")
    panel_title(
        ax,
        "d",
        "Within-person versus between-person sharing",
        "n=1,712; between/within OR=0.193 (95% CI 0.190–0.197)",
    )
    cbar = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("Species-pair density", fontsize=7)
    cbar.ax.tick_params(labelsize=6.5)

    # c | sampled prevalence, including the 100% spike in the same histogram
    ax = axes[1, 0]
    counts, edges = np.histogram(ge10["individual_gene_prev"], bins=np.linspace(0, 1, 21))
    centres = (edges[:-1] + edges[1:]) / 2
    colors = np.where(centres >= 0.975, HGT_TEAL, LIGHT_GREY)
    ax.bar(centres * 100, counts, width=4.6, color=colors, edgecolor=INK, linewidth=0.3)
    full_count = int(np.isclose(ge10["individual_gene_prev"], 1.0).sum())
    full_fraction = full_count / len(ge10)
    ax.annotate(
        f"{full_count:,}/{len(ge10):,} ({100 * full_fraction:.1f}%)\ndetected in every sampled isolate",
        xy=(97.5, counts[-1]),
        xytext=(58, counts[-1] * 0.88),
        ha="left",
        va="top",
        fontsize=7,
        color=INK,
        arrowprops={"arrowstyle": "-", "lw": 0.6, "color": INK},
    )
    ax.set_xlim(0, 102)
    ax.set_xlabel("Within-participant gene prevalence among cultured isolates (%)")
    ax.set_ylabel("Query-side participant–gene–species records")
    style_axis(ax, "y")
    panel_title(
        ax,
        "c",
        "Sampled prevalence of HGT-linked genes",
        "≥10 genomes per participant–species stratum; sampled prevalence ≠ fixation",
    )

    # d | coverage threshold audit; no upstream exclusion is claimed
    ax = axes[0, 1]
    hb = ax.hexbin(
        coverage["coverage_genome1"],
        coverage["coverage_genome2"],
        C=coverage["n_events"],
        reduce_C_function=np.sum,
        gridsize=60,
        xscale="log",
        yscale="log",
        mincnt=1,
        norm=LogNorm(),
        cmap="magma",
        linewidths=0,
    )
    ax.axvline(0.2, color=IBD_CORAL, lw=0.8, ls="--")
    ax.axhline(0.2, color=IBD_CORAL, lw=0.8, ls="--")
    ax.set_xlabel("Relative contig coverage, genome 1")
    ax.set_ylabel("Relative contig coverage, genome 2")
    style_axis(ax, "none")
    panel_title(
        ax,
        "b",
        "Contig-depth support",
        f"{int(cov_pass):,}/{cov_total:,} segments pass both endpoints ≥0.2 ({100 * cov_pass / cov_total:.2f}%)",
    )
    cbar = fig.colorbar(hb, ax=ax, fraction=0.045, pad=0.02)
    cbar.set_label("HGT segments per hexagon", fontsize=7)
    cbar.ax.tick_params(labelsize=6.5)
    fig.savefig(output, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()

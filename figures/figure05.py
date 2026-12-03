#!/usr/bin/env python3
"""Draw Figure 5, HGT stratified by mobile-element context from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import math
from matplotlib.collections import PathCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrow, Patch, Polygon, Rectangle

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "figure05"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "figure05.pdf"
matplotlib.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.65})

TYPE_DATA = data_dir / "panel_A_within_by_type_plot_data.csv"
TYPE_STATS = data_dir / "panel_A_within_directional_permutation_statistics.csv"
PLASMID_PHY = data_dir / "panel_B_phylogeny_health_IBD_plot_data.csv"
PLASMID_REPS = data_dir / "panel_B_circular_plasmid_representatives.csv"
PLASMID_GENES = data_dir / "panel_B_circular_plasmid_gene_annotations.csv"
PLASMID_COPY = data_dir / "panel_B_module_depth_plot_data.csv"
PLASMID_COPY_STATS = data_dir / "panel_B_module_depth_statistics.csv"
PHAGE_LENGTH = data_dir / "panel_C_phage_fragment_length_phylogeny_by_cohort.csv"
PHAGE_GENES = data_dir / "panel_C_118kb_phold_gene_annotations.csv"
PHAGE_CASSETTE = data_dir / "cassette_genes.csv"
PHAGE_ABUND = data_dir / "118kb_composite_sample_abundance.tsv"


INK = "#222B31"
MUTED = "#66727A"
GRID = "#E2E7E9"
HEALTH = "#45AFC4"
CROHN = "#C9557E"
NAVY = "#2C5579"
AMBER = "#D79A2B"
TEAL = "#3E8F7F"
MIDBLUE = "#4E79A7"
GREY = "#98A2A7"
LIGHT_GREY = "#D7DDE0"
PALE_BLUE = "#DDEAF2"
PALE_GOLD = "#F5E3B7"


def blend_with_white(hex_colour: str, opacity: float) -> str:
    """Return the solid RGB colour produced by compositing over white."""
    value = hex_colour.lstrip("#")
    rgb = [int(value[i:i + 2], 16) for i in (0, 2, 4)]
    mixed = [round(255 * (1 - opacity) + channel * opacity) for channel in rgb]
    return "#" + "".join(f"{channel:02X}" for channel in mixed)


HEALTH_POINT = blend_with_white(HEALTH, 0.66)
CROHN_POINT = blend_with_white(CROHN, 0.66)
HEALTH_LIGHT_POINT = blend_with_white(HEALTH, 0.26)
CROHN_LIGHT_POINT = blend_with_white(CROHN, 0.26)
HEALTH_BOX = blend_with_white(HEALTH, 0.48)
CROHN_BOX = blend_with_white(CROHN, 0.48)
PHAGE_POINT = blend_with_white(CROHN, 0.34)
PAIR_LINE = blend_with_white("#AAB3B7", 0.46)


def panel_label(ax: plt.Axes, label: str, x: float = -0.15, y: float = 1.10) -> None:
    ax.text(x, y, label, transform=ax.transAxes, fontsize=12, fontweight="bold", va="top", color=INK)


def style_axis(ax: plt.Axes, grid: str | None = "y") -> None:
    ax.spines[["top", "right"]].set_visible(False)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.45)
    ax.tick_params(labelsize=8, length=2.5, width=0.6, colors=INK)
    ax.set_axisbelow(True)


def pformat(value: float) -> str:
    if value < 1e-3:
        return f"{value:.1e}".replace("e-0", "e-")
    return f"{value:.3f}"


def plot_plasmid_hgt(ax: plt.Axes) -> None:
    data = pd.read_csv(PLASMID_PHY)
    data = data.loc[data["Type"].eq("Plasmid")].copy()
    ax.vlines(
        data["Average_Distance"],
        data["within_Health"],
        data["within_IBD"],
        color="#AAB3B7",
        lw=0.45,
        alpha=0.40,
    )
    ax.scatter(data["Average_Distance"], data["within_Health"], s=8, color=HEALTH, alpha=0.66, edgecolors="none")
    ax.scatter(data["Average_Distance"], data["within_IBD"], s=8, color=CROHN, alpha=0.66, edgecolors="none")
    hit = data.loc[data["pair_key"].astype(str).isin(["233_3-338_1", "338_1-233_3"])]
    if hit.empty:
        hit = data.loc[
            data["Species_Pair"].astype(str).str.contains("233_3")
            & data["Species_Pair"].astype(str).str.contains("338_1")
        ]
    if len(hit) != 1:
        raise RuntimeError(f"Expected one 233_3–338_1 plasmid row; found {len(hit)}")
    row = hit.iloc[0]
    ax.vlines(row.Average_Distance, row.within_Health, row.within_IBD, color=NAVY, lw=1.5, zorder=4)
    ax.scatter(
        [row.Average_Distance, row.Average_Distance],
        [row.within_Health, row.within_IBD],
        s=34,
        c=[HEALTH, CROHN],
        edgecolors=NAVY,
        linewidths=0.75,
        zorder=5,
    )
    ax.annotate(
        "S. parasanguinis D–B. longum\n233_3–338_1",
        (row.Average_Distance, max(row.within_Health, row.within_IBD)),
        xytext=(-10, 13),
        textcoords="offset points",
        ha="center",
        fontsize=8,
        fontweight="bold",
        color=NAVY,
        arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.55),
    )
    ax.set_title("Long-distance plasmid-linked HGT", loc="left", fontsize=9, color=NAVY, pad=3)
    ax.set_xlabel("Species-pair phylogenetic distance")
    ax.set_ylabel("Median HGT rate")
    ax.set_xlim(-0.05, 2.65)
    ax.set_ylim(-0.02, 0.86)
    ax.legend(
        handles=[
            Line2D([], [], marker="o", ls="none", color=HEALTH, label="Healthy", markersize=3.5),
            Line2D([], [], marker="o", ls="none", color=CROHN, label="Crohn", markersize=3.5),
        ],
        frameon=False,
        ncol=4,
        fontsize=8,
        loc="upper right",
        handletextpad=0.35,
        columnspacing=0.8,
    )
    style_axis(ax, "y")
    panel_label(ax, "d")


def _theta(bp: np.ndarray | float, length: int) -> np.ndarray | float:
    return np.pi / 2 - np.asarray(bp) / length * 2 * np.pi


def plot_circular_module(ax: plt.Axes, module_id: str) -> None:
    reps = pd.read_csv(PLASMID_REPS)
    genes = pd.read_csv(PLASMID_GENES)
    rep = reps.loc[reps["rep_label"].eq(module_id)].iloc[0]
    subset = genes.loc[genes["locus_id"].eq(module_id)].copy()
    length = int(rep["length"])
    colors = {
        "Replication": TEAL,
        "Mobilization": MIDBLUE,
        "Conjugation": AMBER,
        "Accessory / membrane": GREY,
    }
    ax.add_patch(Circle((0, 0), 1.035, fill=False, color=LIGHT_GREY, lw=5.0, zorder=0))
    for _, row in subset.iterrows():
        vertices = circular_arrow_vertices(float(row.start), float(row.end), int(row.strand), length)
        ax.add_patch(Polygon(vertices, closed=True, facecolor=colors[row["class"]], edgecolor="white", lw=0.25))
        midpoint = (float(row.start) + float(row.end)) / 2
        angle = float(_theta(midpoint, length))
        anchor = np.array([1.03 * np.cos(angle), 1.03 * np.sin(angle)])
        label_xy = np.array([1.30 * np.cos(angle), 1.30 * np.sin(angle)])
        ha = "left" if label_xy[0] >= 0 else "right"
        ax.plot([anchor[0], label_xy[0]], [anchor[1], label_xy[1]], color=MUTED, lw=0.35)
        ax.text(label_xy[0], label_xy[1], row.label, ha=ha, va="center", fontsize=8, color=INK)
    module_name = "Module A" if "Module_A" in module_id else "Module B"
    ax.text(0, 0.22, module_name, ha="center", va="center", fontsize=8.5, fontweight="bold", color=NAVY)
    ax.text(0, -0.04, f"{length:,} bp", ha="center", va="center", fontsize=8, color=INK)
    ax.text(0, -0.29, f"circular · n={int(rep['n_members'])}", ha="center", va="center", fontsize=8, color=MUTED)
    ax.set_xlim(-1.52, 1.52)
    ax.set_ylim(-1.44, 1.44)
    ax.set_aspect("equal")
    ax.axis("off")


def plot_plasmid_maps(parent_spec, fig: plt.Figure) -> None:
    inner = parent_spec.subgridspec(1, 2, wspace=0.06)
    ax_a = fig.add_subplot(inner[0, 0])
    ax_b = fig.add_subplot(inner[0, 1])
    panel_label(ax_a, "e", x=-0.16, y=1.22)
    plot_circular_module(ax_a, "01_Module_A_4896bp_n29")
    plot_circular_module(ax_b, "02_Module_B_3683bp_n26")
    ax_a.text(-0.05, 1.14, "Transferred circular plasmids", transform=ax_a.transAxes, fontsize=9, fontweight="bold", color=NAVY, ha="left")
    ax_a.text(
        -0.05,
        1.055,
        "Exact-deduplicated representatives",
        transform=ax_a.transAxes,
        fontsize=8,
        color=MUTED,
        ha="left",
    )
    handles = [
        Patch(facecolor=TEAL, label="Replication"),
        Patch(facecolor=MIDBLUE, label="Mobilization"),
        Patch(facecolor=AMBER, label="Conjugation"),
        Patch(facecolor=GREY, label="Accessory"),
    ]
    ax_b.legend(
        handles=handles,
        ncol=2,
        frameon=False,
        fontsize=8,
        loc="lower center",
        bbox_to_anchor=(-0.06, -0.22),
        handlelength=0.9,
        handletextpad=0.3,
        columnspacing=0.65,
    )


def plot_copy_number(ax: plt.Axes) -> None:
    data = pd.read_csv(PLASMID_COPY)
    stats = pd.read_csv(PLASMID_COPY_STATS).set_index("module")
    arrays: list[np.ndarray] = []
    labels: list[str] = []
    for module in ["Module A", "Module B"]:
        subset = data.loc[data["module"].eq(module)]
        healthy = subset.loc[subset["Cohort"].eq("DAG3"), "contig_depth"].to_numpy()
        crohn = subset.loc[subset["Cohort"].eq("RISEUP"), "contig_depth"].to_numpy()
        arrays.extend([healthy, crohn])
        labels.extend([f"Healthy\nn={len(healthy)}", f"Crohn\nn={len(crohn)}"])
    positions = [0, 1, 2.65, 3.65]
    _box_points(ax, arrays, positions, [HEALTH, CROHN, HEALTH, CROHN], seed=5152)
    ax.set_yscale("log")
    ax.set_ylim(0.24, 420)
    ax.set_xlim(-0.6, 4.25)
    ax.set_xticks(positions, labels)
    ax.set_ylabel("Copy number")
    ax.set_title("Plasmid copy number", loc="left", fontsize=9, color=NAVY, pad=3)
    ax.text(0.5, 255, "Module A", ha="center", va="bottom", fontsize=8, color=NAVY, fontweight="bold")
    ax.text(3.15, 255, "Module B", ha="center", va="bottom", fontsize=8, color=NAVY, fontweight="bold")
    for center, module in [(0.5, "Module A"), (3.15, "Module B")]:
        stat = stats.loc[module]
        ax.text(
            center,
            188,
            f"P={pformat(float(stat.p_wilcox))}\nmedian {stat.median_Health:.1f} vs {stat.median_IBD:.1f}",
            ha="center",
            va="top",
            fontsize=8,
            color=INK,
            linespacing=0.95,
        )
    style_axis(ax, "y")


def plot_phage_hgt(ax: plt.Axes) -> None:
    data = pd.read_csv(PHAGE_LENGTH)
    data = data.loc[data["Cohort"].eq("IBD")].copy()
    sizes = 6 + 6.5 * np.sqrt(data["n_raw_event_rows_collapsed"].clip(lower=1))
    ax.scatter(
        data["phylogenetic_distance"],
        data["fragment_length_kb"],
        s=sizes,
        color=CROHN,
        alpha=0.34,
        edgecolors="white",
        linewidths=0.22,
        rasterized=True,
    )
    hit = data.loc[np.isclose(data.fragment_length_kb, 118.076, atol=0.0005)]
    if len(hit) != 1:
        raise RuntimeError(f"Expected one 118-kb reference-element row; found {len(hit)}")
    row = hit.iloc[0]
    ax.scatter(
        row.phylogenetic_distance,
        row.fragment_length_kb,
        s=58,
        marker="D",
        facecolor=AMBER,
        edgecolor="#725315",
        linewidth=0.8,
        zorder=5,
    )
    ax.annotate(
        "118.1-kb composite element",
        (row.phylogenetic_distance, row.fragment_length_kb),
        xytext=(1.18, 110),
        fontsize=8,
        fontweight="bold",
        color=NAVY,
        arrowprops=dict(arrowstyle="-", color=NAVY, lw=0.55),
    )
    ax.set_title("Phage-associated HGT in Crohn's disease", loc="left", fontsize=9, color=NAVY, pad=3)
    ax.set_xlabel("Species-pair phylogenetic distance")
    ax.set_ylabel("Transferred fragment length (kb)")
    ax.set_xlim(-0.03, 2.68)
    ax.set_ylim(0, 130)
    style_axis(ax, "both")
    panel_label(ax, "g")


def _linear_gene_arrow(ax: plt.Axes, row, y: float, height: float, color: str, head_bp: float = 0.85) -> None:
    x1, x2 = float(row.x1), float(row.x2)
    direction = int(row.direction)
    if direction >= 0:
        start, dx = x1, x2 - x1
    else:
        start, dx = x2, x1 - x2
    ax.add_patch(
        FancyArrow(
            start,
            y,
            dx,
            0,
            width=height,
            head_width=height * 1.85,
            head_length=min(head_bp, abs(dx) * 0.42),
            length_includes_head=True,
            facecolor=color,
            edgecolor="none",
        )
    )


def plot_phage_architecture(ax: plt.Axes) -> None:
    genes = pd.read_csv(PHAGE_GENES)
    cassette = pd.read_csv(PHAGE_CASSETTE)
    role_colors = {
        "Phage structure / packaging": NAVY,
        "Replication / integration": TEAL,
        "Nutrient acquisition": AMBER,
        "Other annotated": GREY,
        "Hypothetical": LIGHT_GREY,
    }
    # Full-length element, compressed into one compact column.
    regions = [
        (0.232, 33.943, PALE_BLUE, "Phage-like block 1"),
        (33.944, 46.013, PALE_GOLD, "Nutrient cassette"),
        (46.014, 117.717, PALE_BLUE, "Phage-like block 2"),
    ]
    for x0, x1, color, _ in regions:
        ax.add_patch(Rectangle((x0, 0.34), x1 - x0, 0.42, facecolor=color, edgecolor="none", zorder=0))
    ax.plot([0, 118.076], [0.55, 0.55], color=INK, lw=0.65, zorder=1)
    for row in genes.itertuples(index=False):
        _linear_gene_arrow(ax, row, 0.55, 0.14, role_colors.get(row.role_simple, GREY), head_bp=0.75)

    key_labels = {
        # label, label x, label y.  Staggered lanes keep a compact map legible.
        12: ("terminase", 4.0, 1.22),
        15: ("DNA polymerase", 19.0, 0.98),
        62: ("tail sheath", 61.0, 1.22),
        69: ("portal", 76.0, 0.98),
        116: ("integrase", 104.0, 1.22),
    }
    cds_number = genes.cds_id.str.rsplit("_", n=1).str[-1].astype(int)
    lookup = genes.set_index(cds_number)
    for cds_id, (text, label_x, ypos) in key_labels.items():
        row = lookup.loc[cds_id]
        midpoint = (float(row.x1) + float(row.x2)) / 2
        ax.annotate(
            text,
            (midpoint, 0.72),
            xytext=(label_x, ypos),
            ha="center",
            va="bottom",
            fontsize=8,
            color=INK,
            arrowprops=dict(arrowstyle="-", color="#879299", lw=0.3),
        )

    ax.text(16.9, 0.20, "33.7 kb", ha="center", va="top", fontsize=8, color=NAVY, fontweight="bold")
    ax.text(39.98, 0.20, "12.1 kb", ha="center", va="top", fontsize=8, color="#9B681A", fontweight="bold")
    ax.text(81.9, 0.20, "71.7 kb", ha="center", va="top", fontsize=8, color=NAVY, fontweight="bold")

    # An in-panel expansion names the four nutrient genes using the original
    # endpoint Bakta/geNomad reconciliation table, not heuristic labels.
    nutrient = cassette.loc[cassette["highlight_label"].isin(["BtuB", "FepB", "FepD", "FepC"])].copy()
    nutrient = nutrient.sort_values("start")
    inset_left, inset_right = 26.0, 92.0
    cassette_start, cassette_end = 33_944.0, 46_013.0
    scale = (inset_right - inset_left) / (cassette_end - cassette_start)
    ax.plot([33.944, 33.944, inset_left], [0.31, -0.08, -0.08], color="#B38A43", lw=0.35)
    ax.plot([46.013, 46.013, inset_right], [0.31, -0.08, -0.08], color="#B38A43", lw=0.35)
    ax.add_patch(Rectangle((inset_left, -0.74), inset_right - inset_left, 0.50, facecolor="#FBF4E3", edgecolor="#D7B26A", lw=0.5))
    for row in nutrient.itertuples(index=False):
        x1 = inset_left + (float(row.start) - cassette_start) * scale
        x2 = inset_left + (float(row.end) - cassette_start) * scale
        proxy = type("Gene", (), {"x1": x1, "x2": x2, "direction": int(row.strand)})
        _linear_gene_arrow(ax, proxy, -0.49, 0.20, AMBER, head_bp=1.55)
    ax.text(inset_left, -0.20, "Nutrient cassette expanded", ha="left", va="bottom", fontsize=8, color="#8A5C13", fontweight="bold")
    ax.text(
        (inset_left + inset_right) / 2,
        -0.86,
        "Cargo: btuB · fepB · fepD · fepC",
        ha="center",
        va="top",
        fontsize=8,
        fontweight="bold",
        color="#8A5C13",
    )
    ax.text(
        (inset_left + inset_right) / 2,
        -1.10,
        "cobalamin / Fe³⁺-siderophore uptake system",
        ha="center",
        va="top",
        fontsize=8,
        color=MUTED,
    )

    ax.set_title("118.1-kb composite phage element", loc="left", fontsize=9, color=NAVY, pad=9)
    ax.set_xlim(0, 118.1)
    ax.set_ylim(-1.28, 1.68)
    ax.set_yticks([])
    ax.set_xticks([0, 30, 60, 90, 118.1], ["0", "30", "60", "90", "118.1"])
    ax.set_xlabel("Element position (kb)")
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=GRID, lw=0.35)
    legend = [
        Patch(facecolor=NAVY, label="Phage structure"),
        Patch(facecolor=TEAL, label="Replication / integration"),
        Patch(facecolor=AMBER, label="Nutrient uptake"),
        Patch(facecolor=LIGHT_GREY, label="Other / hypothetical"),
    ]
    ax.legend(
        handles=legend,
        ncol=4,
        frameon=False,
        fontsize=8,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.34),
        handlelength=1.0,
        handletextpad=0.3,
        columnspacing=0.75,
    )


def plot_phage_abundance(ax: plt.Axes) -> None:
    data = pd.read_csv(PHAGE_ABUND, sep="\t")
    data = data.loc[data["detected_70"].astype(bool)].copy()
    healthy = data.loc[data["group"].eq("Healthy"), "composite_RPKM"].to_numpy()
    crohn = data.loc[data["group"].eq("IBD"), "composite_RPKM"].to_numpy()
    if (len(healthy), len(crohn)) != (469, 148):
        raise RuntimeError(f"Unexpected phage carrier counts: {(len(healthy), len(crohn))}")
    _box_points(ax, [healthy, crohn], [0, 1], [HEALTH, CROHN], seed=5164)
    ax.set_yscale("log")
    ax.set_ylim(0.42, 54)
    ax.set_xlim(-0.55, 1.55)
    ax.set_xticks([0, 1], [f"Healthy\nn={len(healthy)}", f"Crohn\nn={len(crohn)}"])
    ax.set_ylabel("Composite-element RPKM")
    ax.set_title("Element abundance among carriers", loc="left", fontsize=9, color=NAVY, pad=3)
    ax.text(0.5, 0.97, "P=7.5×10⁻⁸", transform=ax.transAxes, ha="center", va="top", fontsize=8)
    style_axis(ax, "y")


def significance_stars(value: float) -> str:
    if value < 1e-4:
        return "****"
    if value < 1e-3:
        return "***"
    if value < 1e-2:
        return "**"
    if value < 0.05:
        return "*"
    return "ns"


def plot_type_boxplot(ax: plt.Axes, mechanism: str, label: str | None = None) -> None:
    """Restore the author's original boxplot-plus-paired-observation design."""
    data = pd.read_csv(TYPE_DATA)
    stats = pd.read_csv(TYPE_STATS).set_index("Type")
    paired = (
        data.loc[data["Type"].eq(mechanism)]
        .pivot(index="Species_Pair", columns="mode", values="median_HGT_rate")
        .dropna(subset=["within_Health", "within_IBD"])
    )
    if len(paired) != 185:
        raise RuntimeError(f"{mechanism}: expected 185 paired species pairs; found {len(paired)}")

    rng = np.random.default_rng(5100 + ["Chromosomal", "Plasmid", "Phage"].index(mechanism))
    for row in paired[["within_Health", "within_IBD"]].itertuples(index=False):
        ax.plot([0, 1], row, color=PAIR_LINE, lw=0.35, zorder=1)

    for xpos, column, outline, point_colour in [
        (0, "within_Health", HEALTH, HEALTH_POINT),
        (1, "within_IBD", CROHN, CROHN_POINT),
    ]:
        values = paired[column].to_numpy(dtype=float)
        ax.boxplot(
            [values],
            positions=[xpos],
            widths=0.34,
            patch_artist=True,
            showfliers=False,
            whis=1.5,
            boxprops={"facecolor": "white", "edgecolor": outline, "linewidth": 1.0, "zorder": 3},
            whiskerprops={"color": outline, "linewidth": 0.8, "zorder": 3},
            capprops={"color": outline, "linewidth": 0.8, "zorder": 3},
            medianprops={"color": outline, "linewidth": 1.15, "zorder": 4},
        )
        ax.scatter(
            rng.normal(xpos, 0.026, len(values)),
            values,
            s=7.0,
            color=point_colour,
            edgecolors="none",
            zorder=5,
        )

    title = "Chromosomal residual" if mechanism == "Chromosomal" else mechanism
    pvalue = float(stats.loc[mechanism, "p"])
    ax.set_title(title, fontsize=9, color=NAVY, pad=3)
    ax.text(
        0.5,
        0.96,
        f"Permutation P={pvalue:.3f}  {significance_stars(pvalue)}",
        transform=ax.transAxes,
        ha="center",
        va="top",
        fontsize=8,
        color=INK,
    )
    ax.set_xlim(-0.25, 1.25)
    ax.set_ylim(-0.01, 1.07)
    ax.set_xticks([0, 1], ["Healthy", "Crohn"])
    style_axis(ax, "y")
    if label:
        panel_label(ax, label)


def _box_points(
    ax: plt.Axes,
    values: list[np.ndarray],
    positions: list[float],
    colors: list[str],
    seed: int,
) -> None:
    """Draw vector boxplots and points without PDF transparency state."""
    fill_lookup = {HEALTH: HEALTH_BOX, CROHN: CROHN_BOX}
    point_lookup = {HEALTH: HEALTH_LIGHT_POINT, CROHN: CROHN_LIGHT_POINT}
    bp = ax.boxplot(
        values,
        positions=positions,
        widths=0.52,
        patch_artist=True,
        showfliers=False,
        medianprops={"color": INK, "lw": 1.1},
        whiskerprops={"color": INK, "lw": 0.6},
        capprops={"color": INK, "lw": 0.6},
        boxprops={"color": INK, "lw": 0.6},
    )
    for box, colour in zip(bp["boxes"], colors):
        box.set_facecolor(fill_lookup[colour])
        box.set_alpha(1.0)
    rng = np.random.default_rng(seed)
    for xpos, array, colour in zip(positions, values, colors):
        ax.scatter(
            rng.normal(xpos, 0.055, len(array)),
            array,
            s=4,
            color=point_lookup[colour],
            edgecolors="none",
            zorder=1,
        )


def circular_arrow_vertices(start: float, end: float, strand: int, length: int) -> np.ndarray:
    """Use a 0.22-radius arrow band instead of the previous 0.32-radius band."""
    head_bp = min(max((end - start + 1) * 0.18, 45), length * 0.03)
    outer_radius, inner_radius, tip_radius = 0.99, 0.77, 0.88
    if strand >= 0:
        body_start, body_end, tip = start, max(start, end - head_bp), end
        body = np.linspace(body_start, body_end, max(5, math.ceil(abs(body_end - body_start) / 24)))
        outer = outer_radius * np.c_[np.cos(_theta(body, length)), np.sin(_theta(body, length))]
        tip_xy = np.array([[tip_radius * np.cos(_theta(tip, length)), tip_radius * np.sin(_theta(tip, length))]])
        inner = inner_radius * np.c_[np.cos(_theta(body[::-1], length)), np.sin(_theta(body[::-1], length))]
        return np.vstack([outer, tip_xy, inner])
    body_start, body_end, tip = min(end, start + head_bp), end, start
    body = np.linspace(body_start, body_end, max(5, math.ceil(abs(body_end - body_start) / 24)))
    outer = outer_radius * np.c_[np.cos(_theta(body[::-1], length)), np.sin(_theta(body[::-1], length))]
    tip_xy = np.array([[tip_radius * np.cos(_theta(tip, length)), tip_radius * np.sin(_theta(tip, length))]])
    inner = inner_radius * np.c_[np.cos(_theta(body, length)), np.sin(_theta(body, length))]
    return np.vstack([outer, tip_xy, inner])


def plot_plasmid_hgt_ai_safe(ax: plt.Axes) -> None:
    """Retain the accepted panel but make both cohort point layers solid RGB."""
    plot_plasmid_hgt(ax)
    points = [artist for artist in ax.collections if isinstance(artist, PathCollection)]
    if len(points) < 3:
        raise RuntimeError(f"Expected three plasmid PathCollections; found {len(points)}")
    for artist, colour in zip(points[:2], [HEALTH_POINT, CROHN_POINT]):
        artist.set_facecolor(colour)
        artist.set_edgecolor("none")
        artist.set_alpha(1.0)
        artist.set_rasterized(False)


def plot_phage_hgt_ai_safe(ax: plt.Axes) -> None:
    """Retain the accepted phage panel but export its dense points as vectors."""
    plot_phage_hgt(ax)
    points = [artist for artist in ax.collections if isinstance(artist, PathCollection)]
    if len(points) < 2:
        raise RuntimeError(f"Expected two phage PathCollections; found {len(points)}")
    points[0].set_facecolor(PHAGE_POINT)
    points[0].set_edgecolor("white")
    points[0].set_alpha(1.0)
    points[0].set_rasterized(False)


def main() -> None:
    fig = plt.figure(figsize=(11.69, 8.27), facecolor="white")
    outer = fig.add_gridspec(3, 1, height_ratios=[0.95, 1.38, 1.43], hspace=0.60)

    top = outer[0].subgridspec(
        1,
        7,
        width_ratios=[0.20, 0.78, 0.32, 0.78, 0.32, 0.78, 0.20],
        wspace=0.0,
    )
    top_axes = [fig.add_subplot(top[0, index]) for index in (1, 3, 5)]
    for ax, mechanism, label in zip(
        top_axes,
        ["Plasmid", "Phage", "Chromosomal"],
        ["a", "b", "c"],
    ):
        plot_type_boxplot(ax, mechanism, label)
    top_axes[0].set_ylabel("Median HGT rate")
    fig.text(
        0.065,
        0.982,
        "Mobile-element-associated HGT is elevated in Crohn's disease",
        fontsize=11,
        fontweight="bold",
        color=NAVY,
        va="top",
    )
    fig.text(
        0.065,
        0.955,
        "185 opportunity-complete species pairs; grey lines connect the same pair",
        fontsize=8,
        color=MUTED,
        va="top",
    )

    middle = outer[1].subgridspec(1, 3, width_ratios=[0.91, 1.15, 1.00], wspace=0.37)
    ax_b1 = fig.add_subplot(middle[0, 0])
    plot_plasmid_hgt_ai_safe(ax_b1)
    plot_plasmid_maps(middle[0, 1], fig)
    ax_b3 = fig.add_subplot(middle[0, 2])
    plot_copy_number(ax_b3)
    panel_label(ax_b3, "f")

    bottom = outer[2].subgridspec(1, 3, width_ratios=[0.91, 1.15, 1.00], wspace=0.37)
    ax_c1 = fig.add_subplot(bottom[0, 0])
    plot_phage_hgt_ai_safe(ax_c1)
    ax_c2 = fig.add_subplot(bottom[0, 1])
    plot_phage_architecture(ax_c2)
    panel_label(ax_c2, "h")
    ax_c3 = fig.add_subplot(bottom[0, 2])
    plot_phage_abundance(ax_c3)
    panel_label(ax_c3, "i")

    fig.subplots_adjust(left=0.070, right=0.985, top=0.905, bottom=0.105)
    fig.savefig(output, facecolor="white")
    plt.close(fig)



if __name__ == "__main__":
    main()

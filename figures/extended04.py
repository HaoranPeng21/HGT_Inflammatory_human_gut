#!/usr/bin/env python3
"""Draw Extended Data Figure 4, structure and carrier context of the 118 kb element from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap, ListedColormap
from matplotlib.patches import Polygon, Rectangle

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "extended04"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "extended04.pdf"
matplotlib.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.65})

ROWS_PATH = data_dir / "figure_99pct_element_plot_rows.csv"
WINDOWS_PATH = data_dir / "figure_99pct_element_alignment_1kb_windows.csv"
STATUS_PATH = data_dir / "figure_99pct_carrier_genomad_status.csv"
REGIONS_PATH = data_dir / "figure_99pct_carrier_genomad_regions.csv"
GENES_PATH = data_dir / "reference_cds.csv"


INK = "#26343A"
MUTED = "#64737A"
GRID = "#E4E9E8"
HOST_BAND = "#F5F7F6"
CONTIG_GREY = "#C9D1D3"
CONTIG_EDGE = "#7D898D"
PHAGE_BLUE = "#4F75A8"
PHAGE_DARK = "#294F7B"
PHAGE_LIGHT = "#DCE8F1"
CASSETTE_GOLD = "#D49A3A"
CASSETTE_LIGHT = "#F5E7C8"
VARIANT_ORANGE = "#B96539"
TEAL = "#4B8A78"
OTHER = "#8A989D"
HYPOTHETICAL = "#D4DADD"

ELEMENT_KB = 118.076
BLOCK1_END = 33.944
CASSETTE_END = 46.013


def panel_heading(
    ax: plt.Axes,
    letter: str,
    title: str,
    subtitle: str,
    *,
    title_y: float = 1.115,
    subtitle_y: float = 1.045,
    subtitle_va: str = "bottom",
) -> None:
    ax.text(
        -0.01,
        title_y,
        letter,
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=11,
        fontweight="bold",
        color=INK,
        clip_on=False,
    )
    ax.text(
        0.01,
        title_y,
        title,
        transform=ax.transAxes,
        ha="left",
        va="bottom",
        fontsize=10.5,
        fontweight="bold",
        color=PHAGE_DARK,
        clip_on=False,
    )
    ax.text(
        0.01,
        subtitle_y,
        subtitle,
        transform=ax.transAxes,
        ha="left",
        va=subtitle_va,
        fontsize=8.0,
        color=MUTED,
        clip_on=False,
    )


def arrow_polygon(x1: float, x2: float, strand: str, y: float = 0.0) -> np.ndarray:
    lo, hi = sorted([x1, x2])
    body_half = 0.095
    head_half = 0.175
    head = min(0.58, max(0.10, (hi - lo) * 0.40))
    if strand == "+":
        return np.array(
            [
                [lo, y - body_half],
                [hi - head, y - body_half],
                [hi - head, y - head_half],
                [hi, y],
                [hi - head, y + head_half],
                [hi - head, y + body_half],
                [lo, y + body_half],
            ]
        )
    return np.array(
        [
            [hi, y - body_half],
            [lo + head, y - body_half],
            [lo + head, y - head_half],
            [lo, y],
            [lo + head, y + head_half],
            [lo + head, y + body_half],
            [hi, y + body_half],
        ]
    )


def classify_role(figure_role: str) -> str:
    role = str(figure_role)
    if "Cobalamin" in role or "siderophore" in role:
        return "Nutrient acquisition"
    if any(x in role for x in ["Head", "Tail", "Lysis", "hallmark"]):
        return "Phage structure / packaging"
    if any(x in role for x in ["Replication", "Integration", "Transcription"]):
        return "Replication / integration"
    if role == "Hypothetical / uncharacterized":
        return "Hypothetical"
    return "Other annotated"


def draw_architecture(ax: plt.Axes, genes: pd.DataFrame) -> None:
    ax.add_patch(Rectangle((0.232, -0.30), BLOCK1_END - 0.232, 0.60, facecolor=PHAGE_LIGHT, edgecolor="none"))
    ax.add_patch(Rectangle((BLOCK1_END, -0.30), CASSETTE_END - BLOCK1_END, 0.60, facecolor=CASSETTE_LIGHT, edgecolor="none"))
    ax.add_patch(Rectangle((CASSETTE_END, -0.30), 117.717 - CASSETTE_END, 0.60, facecolor=PHAGE_LIGHT, edgecolor="none"))
    ax.plot([0, ELEMENT_KB], [0, 0], color="#45545A", lw=0.7, zorder=1)

    role_colors = {
        "Phage structure / packaging": "#4774A7",
        "Replication / integration": TEAL,
        "Nutrient acquisition": CASSETTE_GOLD,
        "Other annotated": OTHER,
        "Hypothetical": HYPOTHETICAL,
    }
    genes = genes.copy()
    genes["x1"] = genes[["start", "end"]].min(axis=1) / 1000
    genes["x2"] = genes[["start", "end"]].max(axis=1) / 1000
    genes["role_simple"] = genes["figure_role"].map(classify_role)
    for row in genes.itertuples(index=False):
        ax.add_patch(
            Polygon(
                arrow_polygon(row.x1, row.x2, row.strand),
                closed=True,
                facecolor=role_colors[row.role_simple],
                edgecolor="white",
                linewidth=0.15,
                zorder=2,
            )
        )

    label_map = {
        12: "terminase",
        20: "helicase",
        32: "baseplate",
        43: "BtuB/Fep cassette",
        62: "tail sheath",
        69: "portal",
        116: "integrase",
    }
    genes["cds_number"] = genes.cds_id.str.rsplit("_", n=1).str[-1].astype(int)
    selected = genes.loc[genes["cds_number"].isin(label_map)].copy()
    selected["mid"] = (selected["x1"] + selected["x2"]) / 2
    label_y = {
        12: 0.55,
        20: 0.85,
        32: 0.58,
        43: 0.90,
        62: 0.58,
        69: 0.85,
        116: 0.60,
    }
    for row in selected.itertuples(index=False):
        y2 = label_y[row.cds_number]
        ax.plot([row.mid, row.mid], [0.20, y2 - 0.09], color=MUTED, lw=0.45, zorder=1)
        ax.text(row.mid, y2, label_map[row.cds_number], ha="center", va="bottom", fontsize=8.0, color=INK)

    ax.text(17.0, -0.43, "Phage-like block 1\n33.7 kb", ha="center", va="top", fontsize=8.0, fontweight="bold", color=PHAGE_DARK, linespacing=0.95)
    ax.text(40.0, -0.43, "Nutrient cassette\n12.1 kb", ha="center", va="top", fontsize=8.0, fontweight="bold", color="#8D5C17", linespacing=0.95)
    ax.text(82.0, -0.43, "Phage-like block 2\n71.7 kb", ha="center", va="top", fontsize=8.0, fontweight="bold", color=PHAGE_DARK, linespacing=0.95)

    ax.set_xlim(0, 118.1)
    ax.set_ylim(-0.83, 1.12)
    ax.set_xticks([0, 30, 60, 90, 118.1], ["0", "30", "60", "90", "118.1"])
    ax.set_yticks([])
    ax.set_xlabel("Reference position (kb)", fontsize=9)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="x", labelsize=8, length=3, color=CONTIG_EDGE)
    ax.grid(axis="x", color=GRID, lw=0.45)
    ax.set_axisbelow(True)
    panel_heading(ax, "A", "118.1-kb reference architecture", "Phold-refined directional CDS map")


def row_metadata(rows: pd.DataFrame) -> tuple[pd.DataFrame, list[float]]:
    rows = rows.sort_values("plot_rank").reset_index(drop=True).copy()
    rows["y_index"] = np.arange(len(rows))
    host_changes = []
    for idx in range(1, len(rows)):
        if rows.loc[idx, "host_group_rank"] != rows.loc[idx - 1, "host_group_rank"]:
            host_changes.append(float(idx))
    return rows, host_changes


def short_row_label(row: pd.Series) -> str:
    host = str(row["host_label"])
    if host.startswith("unknown_host"):
        host = "host unknown"
    return f"{row['species_label']} ({row['secondary_cluster']})  ·  {host}"


def draw_alignment(ax: plt.Axes, rows: pd.DataFrame, windows: pd.DataFrame, host_changes: list[float]) -> None:
    n = len(rows)
    n_bins = int(np.ceil(windows["bin_end_bp"].max() / 1000))
    matrix = np.full((n, n_bins), np.nan)
    rank_to_index = dict(zip(rows["plot_rank"], rows["y_index"]))
    for row in windows.itertuples(index=False):
        idx = rank_to_index[int(row.plot_rank)]
        b = int(row.bin_start_bp // 1000)
        if b < n_bins:
            matrix[idx, b] = float(row.difference_bases)

    cmap = LinearSegmentedColormap.from_list(
        "sequence_differences",
        ["#EDF3F6", "#C8DDE8", "#F0D9A5", "#D99C57", VARIANT_ORANGE],
        N=256,
    )
    cmap.set_bad("#F7F8F8")
    # Use a vector QuadMesh rather than imshow so Illustrator receives editable
    # cells instead of an embedded raster image.
    bounds = np.linspace(0, 65, 27)
    discrete_colors = [cmap((i + 0.5) / 26) for i in range(26)]
    vector_cmap = ListedColormap(discrete_colors, name="sequence_differences_vector")
    vector_cmap.set_bad("#F7F8F8")
    norm = BoundaryNorm(bounds, vector_cmap.N, clip=True)
    x_edges = np.linspace(0, ELEMENT_KB, n_bins + 1)
    y_edges = np.arange(n + 1)
    ax.pcolormesh(
        x_edges,
        y_edges,
        matrix,
        cmap=vector_cmap,
        norm=norm,
        shading="flat",
        rasterized=False,
        zorder=1,
    )
    for i, row in rows.iterrows():
        if bool(row["is_exact"]):
            ax.add_patch(Rectangle((0, i), ELEMENT_KB, 1, fill=False, edgecolor=PHAGE_DARK, linewidth=0.9, zorder=3))
            ax.scatter(
                [ELEMENT_KB + 1.55], [i + 0.5], s=19,
                facecolor=PHAGE_DARK, edgecolor="white", linewidth=0.45,
                zorder=5, clip_on=False,
            )
        ax.text(
            ELEMENT_KB + 3.0, i + 0.5, row["identity_label"],
            ha="left", va="center", fontsize=8.0, color=MUTED,
            clip_on=False,
        )
    for y in host_changes:
        ax.axhline(y, color="#C9D1D3", lw=0.55, zorder=4)
    ax.axvline(BLOCK1_END, color=PHAGE_BLUE, linestyle=(0, (3, 2)), lw=0.65, zorder=4)
    ax.axvline(CASSETTE_END, color=CASSETTE_GOLD, linestyle=(0, (3, 2)), lw=0.65, zorder=4)

    # The plotted reference interval is exactly the same 0–118.1-kb span as
    # panel A. Identity labels sit outside the axis without altering the scale.
    ax.set_xlim(0, 118.1)
    ax.set_ylim(n, 0)
    ax.set_xticks([0, 30, 60, 90, 118.1], ["0", "30", "60", "90", "118.1"])
    ax.set_yticks(np.arange(n) + 0.5, [short_row_label(r) for _, r in rows.iterrows()])
    ax.tick_params(axis="y", labelsize=8.0, length=0, pad=3)
    ax.tick_params(axis="x", labelsize=8.0, length=3, color=CONTIG_EDGE)
    ax.set_xlabel("Reference position (kb)", fontsize=9)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.45, zorder=0)
    ax.set_axisbelow(True)
    panel_heading(
        ax,
        "B",
        "Reference-aligned sequence differences",
        "1-kb windows; navy outline/dot marks the three exact full-length matches",
    )

    cax = ax.inset_axes([0.50, -0.205, 0.37, 0.035])
    for lo, hi, color in zip(bounds[:-1], bounds[1:], discrete_colors):
        cax.add_patch(Rectangle((lo, 0), hi - lo, 1, facecolor=color, edgecolor="none"))
    cax.set_xlim(0, 65)
    cax.set_ylim(0, 1)
    cax.set_yticks([])
    cax.set_xticks([0, 20, 40, 60])
    cax.tick_params(axis="x", labelsize=8, length=2)
    cax.set_title("Nonmatch / indel bases per 1 kb", fontsize=8, color=INK, pad=4)
    cax.spines[:].set_visible(False)


def draw_contigs(ax: plt.Axes, rows: pd.DataFrame, regions: pd.DataFrame, host_changes: list[float]) -> None:
    rows = rows.copy()
    rows["contig_kb"] = rows["contig_length_bp"] / 1000
    rows["element_start_kb"] = rows["element_start_1based"] / 1000
    rows["element_end_kb"] = rows["element_end_1based"] / 1000
    regions = regions.merge(rows[["genome_id", "y_index"]], on="genome_id", how="inner")
    regions["region_start_kb"] = pd.to_numeric(regions["region_start_1based"]) / 1000
    regions["region_end_kb"] = pd.to_numeric(regions["region_end_1based"]) / 1000
    max_contig = float(np.ceil(rows["contig_kb"].max() / 50) * 50)
    label_x = max_contig + 18
    xmax = max_contig + 250
    n = len(rows)

    host_groups = rows.groupby("host_group_rank", sort=True)["y_index"].agg(["min", "max"])
    for group_rank, r in host_groups.iterrows():
        if int(group_rank) % 2 == 0:
            ax.add_patch(Rectangle((0, r["min"]), xmax, r["max"] - r["min"] + 1, facecolor=HOST_BAND, edgecolor="none", zorder=0))

    for _, row in rows.iterrows():
        y = row["y_index"] + 0.5
        ax.plot([0, row["contig_kb"]], [y, y], color=CONTIG_GREY, lw=5.0, solid_capstyle="butt", zorder=1)
        ax.plot([row["element_start_kb"], row["element_end_kb"]], [y, y], color=PHAGE_LIGHT, lw=9.0, solid_capstyle="butt", zorder=2)
        v = regions.loc[(regions["genome_id"] == row["genome_id"]) & (regions["call_type"] == "geNomad virus/provirus")]
        for vr in v.itertuples(index=False):
            ax.plot([vr.region_start_kb, vr.region_end_kb], [y, y], color=PHAGE_DARK, lw=5.0, solid_capstyle="butt", zorder=3)
        p = regions.loc[(regions["genome_id"] == row["genome_id"]) & (regions["call_type"] == "geNomad plasmid")]
        for pr in p.itertuples(index=False):
            ax.plot([pr.region_start_kb, pr.region_end_kb], [y + 0.18, y + 0.18], color=TEAL, lw=1.7, solid_capstyle="butt", zorder=3)

        if row["element_strand"] == "+":
            start, end = row["element_start_kb"], row["element_end_kb"]
        else:
            start, end = row["element_end_kb"], row["element_start_kb"]
        ax.annotate(
            "",
            xy=(end, y),
            xytext=(start, y),
            arrowprops=dict(arrowstyle="-|>", color=PHAGE_DARK, lw=0.65, mutation_scale=6.5, shrinkA=0, shrinkB=0),
            zorder=4,
        )
        label = f"c{row['contig']} · {row['contig_kb']:.1f} kb"
        ax.text(label_x, y, label, ha="left", va="center", fontsize=8.0, color=MUTED)

    for y in host_changes:
        ax.axhline(y, color="#C9D1D3", lw=0.55, zorder=5)
    ax.set_xlim(0, xmax)
    ax.set_ylim(n, 0)
    ax.set_xticks([0, 300, 600])
    ax.set_yticks([])
    ax.set_xlabel("Position on assembled contig (kb)", fontsize=9)
    ax.tick_params(axis="x", labelsize=8, length=3, color=CONTIG_EDGE)
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.grid(axis="x", color=GRID, lw=0.45)
    ax.set_axisbelow(True)
    panel_heading(
        ax,
        "C",
        "Complete-contig context",
        "Grey: contig · blue: ≥99% element · navy: geNomad\nArrows: orientation · rows align one-to-one with B",
        title_y=1.120,
        subtitle_y=1.070,
        subtitle_va="top",
    )


def validate_inputs(rows: pd.DataFrame, windows: pd.DataFrame, status: pd.DataFrame, regions: pd.DataFrame) -> dict[str, object]:
    checks = {
        "carrier_genomes": int(rows["genome_id"].nunique()),
        "species": int(rows["species"].nunique()),
        "exact_full_length": int(rows["is_exact"].astype(bool).sum()),
        "window_rows": int(len(windows)),
        "status_rows": int(len(status)),
        "region_rows": int(len(regions)),
        "all_rows_have_windows": bool(set(rows["genome_id"]) <= set(windows["genome_id"])),
        "all_rows_have_status": bool(set(rows["genome_id"]) <= set(status["genome_id"])),
        "all_rows_have_regions": bool(set(rows["genome_id"]) <= set(regions["genome_id"])),
    }
    if checks["carrier_genomes"] != 26 or checks["species"] != 11 or checks["exact_full_length"] != 3:
        raise RuntimeError(f"Unexpected biological summary: {checks}")
    if not all(checks[k] for k in ["all_rows_have_windows", "all_rows_have_status", "all_rows_have_regions"]):
        raise RuntimeError(f"Incomplete source coverage: {checks}")
    return checks


def main() -> None:
    rows = pd.read_csv(ROWS_PATH)
    windows = pd.read_csv(WINDOWS_PATH)
    status = pd.read_csv(STATUS_PATH)
    regions = pd.read_csv(REGIONS_PATH)
    genes = pd.read_csv(GENES_PATH)
    rows, host_changes = row_metadata(rows)
    validate_inputs(rows, windows, status, regions)

    fig = plt.figure(figsize=(11.6929, 8.2677), facecolor="white")
    # Exact geometry contract:
    #   A and B share x0, width and the 0–118.1-kb reference scale.
    #   B and C share y0, height, row order and y limits.
    left_x, left_w = 0.255, 0.390
    row_y, row_h = 0.140, 0.420
    ax_arch = fig.add_axes([left_x, 0.730, left_w, 0.140])
    ax_align = fig.add_axes([left_x, row_y, left_w, row_h])
    ax_contig = fig.add_axes([0.720, row_y, 0.265, row_h])

    draw_architecture(ax_arch, genes)
    draw_alignment(ax_align, rows, windows, host_changes)
    draw_contigs(ax_contig, rows, regions, host_changes)

    fig.suptitle(
        "A near-identical 118-kb phage-derived element spans multiple gut bacterial species",
        x=0.045,
        y=0.970,
        ha="left",
        va="top",
        fontsize=12.0,
        fontweight="bold",
        color="#1E374E",
    )
    fig.text(
        0.045,
        0.936,
        "Twenty-six carriers from 11 species share ≥99% reference coverage and ≥99% identity; three are exact across the full sequence.",
        ha="left",
        va="top",
        fontsize=9.0,
        color=MUTED,
    )
    fig.savefig(output, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()

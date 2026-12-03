#!/usr/bin/env python3
"""Draw Figure 7, pangenome associations and species abundance from the private plotting inputs."""

import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

data_dir = Path(os.environ.get("HGT_DATA_DIR", "data")) / "figure07"
out_dir = Path(os.environ.get("HGT_OUTPUT_DIR", "results"))
out_dir.mkdir(parents=True, exist_ok=True)
output = out_dir / "figure07.pdf"
matplotlib.rcParams.update({"font.size": 8, "pdf.fonttype": 42, "axes.linewidth": 0.65})

ASSOCIATION = data_dir / "Figure_1A_horizontal_bar_source_data.tsv"
VOLCANO = data_dir / "Figure_source_data_all_COGs.tsv"
CUTOFFS = data_dir / "Figure_source_data_cutoffs.tsv"
TOP20 = data_dir / "Table_top20_HGT_overlap_genes.tsv"
SUMMARY = data_dir / "Table_species_summary.tsv"
AB_EFFECT = data_dir / "Figure_source_data_cohort_effects.tsv"
AB_META = data_dir / "Figure_source_data_two_cohort_meta.tsv"


INK = "#20272C"
MUTED = "#68737A"
GRID = "#E2E7E9"
GREY = "#929CA1"
LIGHT = "#D9DEE1"
CYAN = "#43AFC4"
CORAL = "#C9557E"
AMBER = "#D39A2F"
GREEN = "#83C596"
PURPLE = "#8E7AC5"
ORANGE = "#E89B5C"
BLUE = "#7A9FD0"

SPECIES_ORDER = [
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


def clean_axis(ax: plt.Axes, grid: str | None = None) -> None:
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(labelsize=8.0, length=2.4, width=0.55)
    if grid in {"x", "both"}:
        ax.grid(axis="x", color=GRID, lw=0.42)
    if grid in {"y", "both"}:
        ax.grid(axis="y", color=GRID, lw=0.42)
    ax.set_axisbelow(True)


def panel_b(spec, fig: plt.Figure) -> tuple[plt.Axes, list[plt.Axes]]:
    grid = spec.subgridspec(2, 1, height_ratios=[0.20, 0.80], hspace=0.02)
    head = fig.add_subplot(grid[0, 0]); head.axis("off")
    head.text(0.0, 0.96, "B", fontsize=12, fontweight="bold", color=INK, va="top")
    head.text(0.047, 0.96, "HGT-linked clusters across pangenome association classes", fontsize=10, fontweight="bold", color=INK, va="top")
    head.text(0.047, 0.42, "Labels: HGT fraction · count; stars: BH-FDR versus non-significant.", fontsize=8, color=MUTED, va="top")

    body = grid[1, 0].subgridspec(1, 3, wspace=0.11)
    axes = [fig.add_subplot(body[0, i]) for i in range(3)]
    dat = pd.read_csv(ASSOCIATION, sep="\t")
    dat["association_class"] = dat.association_class.replace({"IBD-associated": "Crohn-associated"})
    classes = ["Non-significant", "Health-associated", "Crohn-associated"]
    colors = {classes[0]: GREY, classes[1]: CYAN, classes[2]: CORAL}
    ypos = np.arange(len(SPECIES_ORDER))[::-1]
    for j, (ax, cls) in enumerate(zip(axes, classes)):
        d = dat.loc[dat.association_class.eq(cls)].set_index("species_label").loc[SPECIES_ORDER].reset_index()
        ax.barh(ypos, d.hgt_percent, height=0.58, color=colors[cls], alpha=0.88)
        for y, row in zip(ypos, d.itertuples(index=False)):
            count = f"{int(row.hgt_genes)/1000:.1f}k" if row.hgt_genes >= 1000 else f"{int(row.hgt_genes)}"
            if count.endswith(".0k"):
                count = count.replace(".0k", "k")
            sig = "" if pd.isna(row.significance) else str(row.significance)
            label = f"{row.hgt_percent:.1f}% · {count}{('  ' + sig) if sig else ''}"
            ax.text(row.hgt_percent + 0.9, y, label, va="center", fontsize=8, color=colors[cls])
        ax.set_xlim(0, 76)
        ax.set_xticks([0, 20, 40, 60], ["0%", "20%", "40%", "60%"])
        ax.set_yticks(ypos)
        if j == 0:
            ax.set_yticklabels([SHORT[s] for s in SPECIES_ORDER], fontsize=8)
        else:
            ax.set_yticklabels([])
        ax.set_title(cls, fontsize=8.5, fontweight="bold", color=colors[cls], pad=4)
        ax.set_xlabel("HGT-linked fraction" if j == 1 else "", fontsize=8)
        clean_axis(ax, "x")
    return head, axes


def display_label(gene: str, annotation: object) -> str:
    ann = "" if pd.isna(annotation) else str(annotation)
    fixed = {
        "group_22212": "Tyrosine-type integrase",
        "group_15681": "TerB tellurite resistance",
        "group_15682": "Prophage-tail protein",
        "group_10714": "Phage portal protein",
        "group_15711": "Reverse transcriptase",
        "group_142": "Conjugal transfer TraG",
        "group_11903": "DUF5119 protein",
        "group_14419": "Relaxase/MOB nuclease",
        "Type VI secretion system, VipA, VC_A0107 or Hcp2": "T6SS VipA/Hcp2",
        "L51-S25-CI-B8 domain-containing protein": "L51/S25/CI-B8 protein",
        "group_23105": "Nucleotidyltransferase",
        "StlD/DarB family beta-ketosynthase": "StlD/DarB ketosynthase",
        "group_23146": "TetR/AcrR regulator",
        "group_16623": "NERD protein",
        "group_7751": "RHH-1 protein",
        "group_498": "ISBad1 helper ATPase IstB",
        "group_409": "SCP protein",
        "group_4486": "Integrase",
        "Glycoside hydrolase family protein": "Glycoside hydrolase",
        "Phage integrase family protein": "Phage integrase",
    }
    if gene in fixed:
        return fixed[gene]
    if gene.startswith("group_") and ann and not ann.lower().startswith(("hypothetical", "uncharacterized")):
        label = ann
    else:
        label = gene
    label = label.replace(" domain-containing protein", " protein").replace(" family protein", " protein")
    label = label.replace("HU family DNA-binding protein", "HU DNA-binding protein")
    return label


def panel_d(spec, fig: plt.Figure) -> tuple[plt.Axes, list[plt.Axes], pd.DataFrame]:
    # A deliberately taller header keeps the panel-level subtitle separate
    # from the three species-specific titles and summaries.
    grid = spec.subgridspec(2, 1, height_ratios=[0.26, 0.74], hspace=0.04)
    head = fig.add_subplot(grid[0, 0]); head.axis("off")
    head.text(0.0, 0.98, "D", fontsize=12, fontweight="bold", color=INK, va="top")
    head.text(0.047, 0.98, "Crohn-associated gene families linked to within-person HGT", fontsize=10, fontweight="bold", color=INK, va="top")
    head.text(0.047, 0.43, "All HGT-linked clusters are diamonds; the 12 strongest significant associations are enlarged and labelled.", fontsize=8, color=MUTED, va="top")

    body = grid[1, 0].subgridspec(1, 3, wspace=0.13)
    axes = [fig.add_subplot(body[0, i]) for i in range(3)]
    points = pd.read_csv(VOLCANO, sep="\t")
    cutoffs = pd.read_csv(CUTOFFS, sep="\t")
    top = pd.read_csv(TOP20, sep="\t")
    summary = pd.read_csv(SUMMARY, sep="\t").set_index("species")
    targets = [
        ("Bacteroides_fragilis__32_1", "B. fragilis (32_1)"),
        ("Bacteroides_uniformis__48_2", "B. uniformis (48_2)"),
        ("Bifidobacterium_adolescentis__335_1", "B. adolescentis (335_1)"),
    ]
    direction_color = {"IBD enriched": CORAL, "Health enriched": CYAN}
    mapping_rows = []

    for i, (ax, (species, title)) in enumerate(zip(axes, targets)):
        dat = points.loc[points.species.eq(species)].copy()
        co = cutoffs.loc[cutoffs.species.eq(species)].copy()
        highlights = top.loc[top.species.eq(species) & top["rank"].le(12)].sort_values("rank").copy()
        labels = highlights.copy()
        sm = summary.loc[species]
        ns = dat.loc[~dat.is_fdr05.astype(bool) & ~dat.is_hgt_overlap.astype(bool)]
        ns_hgt = dat.loc[~dat.is_fdr05.astype(bool) & dat.is_hgt_overlap.astype(bool)]
        sig = dat.loc[dat.is_fdr05.astype(bool) & ~dat.is_hgt_overlap.astype(bool)]
        hgt = dat.loc[dat.is_fdr05.astype(bool) & dat.is_hgt_overlap.astype(bool)]
        selected = dat.loc[dat.gene.isin(highlights.gene)]
        ymax = float(dat.log10p.max())

        ax.scatter(ns.beta, ns.log10p, s=2.6, c=LIGHT, alpha=0.35, edgecolors="none", rasterized=True)
        ax.scatter(ns_hgt.beta, ns_hgt.log10p, s=4.6, marker="D", c=LIGHT,
                   alpha=0.34, edgecolors="none", rasterized=True, zorder=2)
        ax.scatter(sig.beta, sig.log10p, s=4.8, c=sig.direction.map(direction_color), alpha=0.57, edgecolors="none", rasterized=True)
        ax.scatter(hgt.beta, hgt.log10p, s=13.5, marker="D", c=hgt.direction.map(direction_color), alpha=0.88, edgecolors=INK, linewidths=0.22, rasterized=True, zorder=3)
        ax.scatter(selected.beta, selected.log10p, s=23, marker="D", c=selected.direction.map(direction_color), edgecolors=INK, linewidths=0.38, zorder=4)

        label_x = 9.72
        label_y = np.linspace(ymax * 0.96, ymax * 0.12, len(labels))
        for row, yy in zip(labels.itertuples(index=False), label_y):
            point = dat.loc[dat.gene.eq(row.gene)].iloc[0]
            label = display_label(row.gene, row.annotation)
            ax.annotate(label, (point.beta, point.log10p), xytext=(label_x, yy), textcoords="data", ha="right", va="center", fontsize=6, color=INK,
                        bbox=dict(boxstyle="square,pad=0.05", facecolor="white", edgecolor="none", alpha=0.76),
                        arrowprops=dict(arrowstyle="-", color="#ADB4B8", lw=0.30, shrinkA=1, shrinkB=1))
            mapping_rows.append({
                "species": species,
                "species_label": row.species_label,
                "v41_rank": int(row.rank),
                "gene": row.gene,
                "annotation": row.annotation,
                "display_label": label,
                "directly_labelled": True,
                "beta": row.beta,
                "lrt_pvalue": row.lrt_pvalue,
                "fdr": row.fdr,
                "direction": row.direction,
                "hgt_gene_instances": row.hgt_gene_instances,
                "max_overlap_bp": row.max_overlap_bp,
                "selection_rule": "V4.1 HGT-overlap genes ranked by LRT P, then FDR, |beta|, gene; ranks 1–12 displayed",
            })

        for row in co.itertuples(index=False):
            style = "--" if row.cutoff == "Top 50" else ":"
            ax.hlines(row.log10p, -8, 10, color=GREY, lw=0.42, ls=style)
            ax.text(-7.8, row.log10p, "Top 50" if row.cutoff == "Top 50" else "FDR 0.05", fontsize=8, color=MUTED, va="bottom" if row.cutoff == "Top 50" else "top")
        ax.axvline(0, color=GREY, lw=0.52)
        ax.set_xlim(-8, 10)
        ax.set_xticks([-8, -4, 0, 5, 10])
        ax.set_ylim(0, ymax * 1.04)
        ax.set_title(title, loc="left", fontsize=8.5, fontweight="bold", fontstyle="italic", color=INK, pad=15)
        ax.text(0, 1.012, f"n={int(sm.genomes_tested):,} | HGT {int(sm.HGT_overlap_FDR05):,}/{int(sm.FDR05_COGs):,} ({sm.HGT_overlap_percent:.1f}%)",
                transform=ax.transAxes, fontsize=8, color=MUTED, va="bottom")
        ax.set_xlabel(r"$\beta$ (Crohn >0; healthy <0)", fontsize=8)
        ax.set_ylabel(r"$-\log_{10}$(LRT P)" if i == 0 else "", fontsize=8)
        clean_axis(ax, None)

    return head, axes, pd.DataFrame(mapping_rows)


def panel_c_tuned(ax: plt.Axes) -> None:
    effect = pd.read_csv(AB_EFFECT, sep="\t")
    meta = pd.read_csv(AB_META, sep="\t")
    effect["species_label"] = effect.species + " (" + effect.cluster + ")"
    pos = {species: len(SPECIES_ORDER) - 1 - i for i, species in enumerate(SPECIES_ORDER)}
    effect["y"] = effect.species_label.map(pos)
    meta["y_shared"] = meta.species_label.map(pos)
    colors = {
        "Significant, higher in CD": CORAL,
        "Significant, lower in CD": CYAN,
        "Not significant": GREY,
    }
    offsets = {"1000IBD": 0.17, "Nielsen": -0.17}
    markers = {"1000IBD": "o", "Nielsen": "^"}

    for y in range(len(SPECIES_ORDER)):
        ax.axhline(y, color=GRID, lw=0.42, zorder=0)
    ax.axvline(0, color=GREY, lw=0.68, ls=(0, (3, 3)), zorder=1)

    for cohort in ["1000IBD", "Nielsen"]:
        dat = effect.loc[effect.cohort.eq(cohort)].copy()
        yy = dat.y + offsets[cohort]
        point_colors = dat.status.map(colors)
        ax.hlines(yy, dat.lower, dat.upper, color=point_colors, lw=1.20, zorder=2)
        # Base points are ~2x the area used in V4.7, improving legibility at A4.
        ax.scatter(
            dat.effect,
            yy,
            c=point_colors,
            marker=markers[cohort],
            s=58,
            edgecolors="white",
            linewidths=0.68,
            zorder=3,
        )
        sig = dat.loc[dat.significant.astype(bool)]
        if not sig.empty:
            sig_y = sig.y + offsets[cohort]
            ax.scatter(
                sig.effect,
                sig_y,
                c=sig.status.map(colors),
                marker=markers[cohort],
                s=78,
                edgecolors="white",
                linewidths=0.72,
                zorder=4,
            )
            for row in sig.itertuples(index=False):
                # Cohort-specific significance is encoded beside, rather than
                # inside, the marker so the enlarged point remains legible.
                ax.annotate(
                    "*",
                    xy=(row.effect, row.y + offsets[cohort]),
                    xytext=(5.0, 4.2),
                    textcoords="offset points",
                    ha="left",
                    va="center",
                    fontsize=9.2,
                    color=colors[row.status],
                    fontweight="bold",
                    zorder=5,
                    annotation_clip=False,
                )

    for row in meta.itertuples(index=False):
        p = row.pvalue
        ptxt = f"{p:.1e}" if p < 0.001 else f"{p:.3f}".lstrip("0")
        meta_p05 = p < 0.05
        suffix = " **" if p < 0.01 else (" *" if meta_p05 else " ns")
        max_upper = effect.loc[effect.species_label.eq(row.species_label), "upper"].max()
        x = min(max(max_upper + 0.10, 0.75), 1.92)
        ax.text(
            x,
            row.y_shared,
            f"meta P={ptxt}{suffix}",
            fontsize=8,
            color=colors[row.label_color],
            va="center",
            fontweight="bold" if meta_p05 else "normal",
            zorder=6,
        )

    ax.set_xlim(-1.35, 3.35)
    ax.set_ylim(-0.55, 7.55)
    ax.set_xticks([-1, 0, 1, 2, 3])
    ax.set_yticks(
        np.arange(len(SPECIES_ORDER))[::-1],
        [SHORT[s] for s in SPECIES_ORDER],
        fontsize=8,
    )
    ax.set_xlabel(r"$\beta_{CLR}$ (Crohn − healthy)", fontsize=8.5)
    clean_axis(ax, None)


def panel_c_container_tuned(spec, fig: plt.Figure) -> tuple[plt.Axes, plt.Axes]:
    grid = spec.subgridspec(2, 1, height_ratios=[0.26, 0.74], hspace=0.04)
    head = fig.add_subplot(grid[0, 0])
    head.axis("off")
    head.text(0.0, 0.98, "C", fontsize=12, fontweight="bold", color=INK, va="top")
    head.text(
        0.095,
        0.98,
        "CD abundance in 1000IBD and Nielsen",
        fontsize=10,
        fontweight="bold",
        color=INK,
        va="top",
    )
    # The q-value/color and meta-analysis explanations belong in the legend.
    # Only the essential cohort-to-marker mapping remains in the artwork.
    handles = [
        Line2D([], [], marker="o", ls="", color=GREY, markerfacecolor=GREY,
               markeredgecolor="white", markeredgewidth=0.6, label="1000IBD — primary", markersize=6.4),
        Line2D([], [], marker="^", ls="", color=GREY, markerfacecolor=GREY,
               markeredgecolor="white", markeredgewidth=0.6, label="Nielsen — support", markersize=6.8),
    ]
    head.legend(
        handles=handles,
        frameon=False,
        fontsize=8.2,
        ncol=2,
        loc="lower left",
        bbox_to_anchor=(0.082, 0.08),
        handletextpad=0.42,
        columnspacing=0.9,
        borderaxespad=0,
    )
    body = fig.add_subplot(grid[1, 0])
    panel_c_tuned(body)
    return head, body


def main():
    figure = plt.figure(figsize=(297 / 25.4, 210 / 25.4), facecolor="white")
    grid = figure.add_gridspec(
        2, 2, width_ratios=(0.32, 0.68), height_ratios=(0.43, 0.57),
        left=0.145, right=0.985, top=0.965, bottom=0.120,
        wspace=0.25, hspace=0.31,
    )

    a, association_axes = panel_b(grid[0, :], figure)
    b, abundance_axis = panel_c_container_tuned(grid[1, 0], figure)
    c_header, volcano_axes, mapping = panel_d(grid[1, 1], figure)
    for header, label in ((a, "a"), (b, "b"), (c_header, "c")):
        header.texts[0].set_text(label)
    heads = ((a, 0.026), (b, 0.098), (c_header, 0.05))
    for header, offset in heads:
        for title in header.texts[1:]:
            title.set_x(offset)
    c_header.texts[2].set_text("HGT-linked clusters are diamonds, with 12 labelled loci per species.")

    left = volcano_axes[0].get_position().x0
    right = volcano_axes[-1].get_position().x1
    gap = 0.025
    width = (right - left - 2 * gap) / 3
    for index, axis in enumerate(volcano_axes):
        bounds = axis.get_position()
        axis.set_position((left + index * (width + gap), bounds.y0, width, bounds.height))

    handles = [
        Line2D([], [], marker="o", ls="", markerfacecolor=CORAL,
               markeredgecolor="none", label="FDR < 0.05, higher in Crohn"),
        Line2D([], [], marker="o", ls="", markerfacecolor=CYAN,
               markeredgecolor="none", label="FDR < 0.05, lower in Crohn"),
        Line2D([], [], marker="D", ls="", markerfacecolor="white",
               markeredgecolor=INK, markeredgewidth=0.5,
               label="HGT-linked (≥99% CDS coverage)"),
    ]
    figure.legend(handles=handles, frameon=False, loc="lower center",
                  bbox_to_anchor=(0.67, 0.018), ncol=3, fontsize=8,
                  columnspacing=1.1, handletextpad=0.35)

    assert len(mapping) == 36 and mapping.groupby("species").size().eq(12).all()
    figure.canvas.draw()
    renderer = figure.canvas.get_renderer()
    for axis in (association_axes[0], abundance_axis):
        for label in axis.get_yticklabels():
            if label.get_window_extent(renderer).x0 < 5:
                raise ValueError(f"Species label is too close to the page edge: {label.get_text()}")
    figure.savefig(output, dpi=420, facecolor="white")
    plt.close(figure)


if __name__ == "__main__":
    main()

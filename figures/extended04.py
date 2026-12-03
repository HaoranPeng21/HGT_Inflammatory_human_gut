#!/usr/bin/env python3
"""Reference annotations, alignment differences and contig context."""
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

data = Path(os.getenv("HGT_DATA_DIR", "data")) / "extended04"
out = Path(os.getenv("HGT_OUTPUT_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)

genes = pd.read_csv(data / "reference_cds.csv")
carriers = pd.read_csv(data / "figure_99pct_element_plot_rows.csv").sort_values("plot_rank")
windows = pd.read_csv(data / "figure_99pct_element_alignment_1kb_windows.csv")
regions = pd.read_csv(data / "figure_99pct_carrier_genomad_regions.csv")
assert len(carriers) == 26 and carriers.species.nunique() == 11 and carriers.is_exact.sum() == 3

fig = plt.figure(figsize=(12, 8), layout="constrained")
grid = fig.add_gridspec(2, 2, height_ratios=(1, 3), width_ratios=(1.15, 1))
a, b, c = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[1, 0]), fig.add_subplot(grid[1, 1])
fig.suptitle("118.1-kb element in 26 carriers from 11 species")

for start, end, label, color in [(0, 33.944, "Phage block 1", "#DDEAF2"),
                                  (33.944, 46.013, "Cassette", "#F5E3B7"),
                                  (46.013, 118.076, "Phage block 2", "#DDEAF2")]:
    a.axvspan(start, end, ymin=0.25, ymax=0.75, color=color)
    a.text((start + end) / 2, 0.19, label, ha="center", fontsize=8)
for row in genes.itertuples(index=False):
    left, right = sorted((row.start / 1000, row.end / 1000))
    x0, x1 = (left, right) if row.strand == "+" else (right, left)
    a.arrow(x0, 0.52, x1 - x0, 0, width=0.06, head_width=0.14,
            head_length=min((right - left) * 0.35, 0.4), length_includes_head=True,
            linewidth=0, color="#2C5579")
a.set(title="a  Reference architecture", xlim=(0, 118.1), ylim=(0, 1), yticks=[], xlabel="Position (kb)")

rank = carriers.genome_id.to_list()
matrix = windows.pivot(index="genome_id", columns="bin_mid_kb", values="difference_bases").reindex(rank)
heat = b.imshow(matrix, aspect="auto", interpolation="nearest", cmap="YlOrBr",
                extent=(0, 118.1, len(carriers) - 0.5, -0.5), vmin=0, vmax=65)
b.set(title="b  Alignment differences", xlabel="Reference position (kb)",
      yticks=np.arange(len(carriers)), yticklabels=carriers.species_label)
b.tick_params(axis="y", labelsize=7)
fig.colorbar(heat, ax=b, orientation="horizontal", shrink=0.55,
             label="Nonmatch / indel bases per 1 kb")

for y, carrier in enumerate(carriers.itertuples(index=False)):
    length = carrier.contig_length_bp / 1000
    start, end = sorted((carrier.element_start_1based / 1000, carrier.element_end_1based / 1000))
    c.barh(y, length, height=0.54, color="#CCD2D5")
    c.barh(y, end - start, left=start, height=0.54, color="#6C9ABF")
    calls = regions.loc[regions.genome_id.eq(carrier.genome_id)]
    for row in calls.itertuples(index=False):
        first, last = sorted((row.region_start_1based / 1000, row.region_end_1based / 1000))
        c.plot([first, last], [y + 0.22, y + 0.22], color="#294F7B", lw=1.5)
    c.text(length + 4, y, carrier.identity_label, va="center", fontsize=7)
c.set(title="c  Contig context", xlim=(0, carriers.contig_length_bp.max() / 1000 + 65),
      ylim=(len(carriers) - 0.5, -0.5), yticks=[], xlabel="Position on assembled contig (kb)")
legend = fig.add_subplot(grid[0, 1])
legend.set_axis_off()
legend.legend(handles=[Patch(color="#CCD2D5", label="Contig"), Patch(color="#6C9ABF", label="Element"),
                       Patch(color="#294F7B", label="geNomad call")],
              loc="center", frameon=False, ncol=3, fontsize=8)
fig.savefig(out / "extended04.pdf")

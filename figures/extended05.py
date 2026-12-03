#!/usr/bin/env python3
"""Permutation results for all 32 C/H COGs."""
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

data = Path(os.getenv("HGT_DATA_DIR", "data")) / "extended05"
out = Path(os.getenv("HGT_OUTPUT_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)

tests = pd.read_csv(data / "supplement_all_32_COG_permutation.csv")
assert len(tests) == 32 and tests.finite_permutation.sum() == 20
tests = tests.sort_values(["perm_p_LRT_undirected", "cog_id"], na_position="last")
colors = {"C": "#4DBBD5", "H": "#00A087", "Other": "#858585", "Sparse": "#C2C2C2"}
groups = np.where(~tests.finite_permutation, "Sparse",
                  np.where(tests.selected_candidate, tests.category, "Other"))
y = np.arange(len(tests))
score = -np.log10(tests.perm_p_LRT_undirected.where(tests.finite_permutation, 1))

fig, ax = plt.subplots(figsize=(11.69, 16.54), layout="constrained")
ax.hlines(y, 0, score, color="#D9DEE1")
ax.scatter(score, y, c=[colors[group] for group in groups], s=30)
for pos, value, p in zip(y, score, tests.perm_p_LRT_undirected):
    if np.isfinite(p):
        ax.text(value + 0.035, pos, f"P={p:.3f}" if p < 0.1 else f"P={p:.2f}", va="center", fontsize=8)
ax.set_yticks(y, tests.display_label)
ax.invert_yaxis()
ax.axvline(-np.log10(0.05), ls="--", color="0.5")
ax.set(xlim=(-0.05, score.max() + 0.45), xlabel="−log₁₀ empirical permutation P",
       title="Participant-label permutation tests for all 32 COGs")
ax.legend(handles=[Patch(color=color, label=key) for key, color in colors.items()],
          loc="lower right", frameon=False)
ax.spines[["top", "right", "left"]].set_visible(False)
fig.savefig(out / "extended05.pdf")

#!/usr/bin/env python3
"""HGT definition and quality checks."""
import os
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

data = Path(os.getenv("HGT_DATA_DIR", "data")) / "extended01"
out = Path(os.getenv("HGT_OUTPUT_DIR", "results"))
out.mkdir(parents=True, exist_ok=True)
fig, ((a, b), (c, d)) = plt.subplots(2, 2, figsize=(11.69, 8.27), layout="constrained")

snps = pd.read_table(data / "ribosomal_snps.tsv").snp_per_2000bp
a.hist(snps, bins=54, color="#8F979C")
a.set(title="a  Cross-species ribosomal divergence", xlabel="SNPs per 2,000 bp", ylabel="Comparisons")
inset = a.inset_axes((0.55, 0.47, 0.42, 0.48))
inset.hist(snps, bins=np.arange(-0.5, 13, 1), color="#8F979C")
inset.set(title="0–12 SNPs", xlim=(-0.5, 12.5))

coverage = pd.read_table(data / "contig_coverage.tsv")
hb = b.hexbin(coverage.coverage_genome1, coverage.coverage_genome2, C=coverage.n_events,
              reduce_C_function=np.sum, gridsize=60, xscale="log", yscale="log",
              bins="log", mincnt=1, cmap="magma")
b.axvline(0.2, color="#C9557E", ls="--")
b.axhline(0.2, color="#C9557E", ls="--")
b.set(title="b  Contig coverage", xlabel="Relative coverage, genome 1", ylabel="Relative coverage, genome 2")
fig.colorbar(hb, ax=b, label="HGT records per hexagon")

prevalence = pd.read_csv(data / "gene_prevalence.csv")
p = prevalence.loc[prevalence.total_genome_count.ge(10), "individual_gene_prev"]
counts, edges = np.histogram(p, bins=np.linspace(0, 1, 21))
c.bar(edges[:-1] * 100, counts, align="edge", width=4.8,
      color=["#B8BEC3"] * 19 + ["#3B8F87"])
c.set(title="c  Sampled prevalence of HGT-linked genes", xlabel="Within-participant gene prevalence (%)",
      ylabel="Participant–gene–species records")

rates = pd.read_csv(data / "within_between_rates.csv")
paired = (rates.assign(rate=rates.HGT / rates.total).pivot(
    index="species_pair", columns="group", values="rate").dropna())
hb = d.hexbin(paired["within"], paired["between"], gridsize=35, bins="log",
              mincnt=1, extent=(0, 1, 0, 1), cmap="Blues")
d.plot([0, 1], [0, 1], color="0.4", lw=0.8, ls="--")
d.set(title="d  Within-person versus between-person sharing", xlim=(0, 1), ylim=(0, 1),
      xlabel="Within-person HGT rate", ylabel="Between-person HGT rate")
d.xaxis.set_major_formatter(PercentFormatter(1))
d.yaxis.set_major_formatter(PercentFormatter(1))
fig.colorbar(hb, ax=d, label="Species pairs per hexagon")

fig.savefig(out / "extended01.pdf")

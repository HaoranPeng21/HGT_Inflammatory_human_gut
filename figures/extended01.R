# HGT definition and quality checks
library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)
library(tidyr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "extended01")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))

snps <- read_tsv(file.path(data, "ribosomal_snps.tsv"),
                 col_select = snp_per_2000bp, show_col_types = FALSE)
a <- ggplot(snps, aes(snp_per_2000bp)) +
  geom_histogram(bins = 54, fill = "#8F979C") +
  labs(title = "a  Cross-species ribosomal divergence", x = "SNPs per 2,000 bp", y = "Comparisons")
close_matches <- ggplot(filter(snps, between(snp_per_2000bp, 0, 12)), aes(snp_per_2000bp)) +
  geom_histogram(binwidth = 1, center = 0, fill = "#8F979C") +
  scale_x_continuous(breaks = seq(0, 12, 3)) +
  coord_cartesian(xlim = c(-0.5, 12.5)) +
  labs(title = "0–12 SNPs", x = NULL, y = NULL) +
  theme_classic(base_size = 8)
a <- a + inset_element(close_matches, left = 0.53, bottom = 0.47, right = 0.98, top = 0.95)

coverage <- read_tsv(file.path(data, "contig_coverage.tsv"), show_col_types = FALSE) |>
  filter(coverage_genome1 > 0, coverage_genome2 > 0)
b <- ggplot(coverage, aes(coverage_genome1, coverage_genome2, z = n_events)) +
  stat_summary_2d(fun = sum, bins = 60) +
  geom_hline(yintercept = 0.2, colour = "#C9557E", linetype = "dashed") +
  geom_vline(xintercept = 0.2, colour = "#C9557E", linetype = "dashed") +
  scale_x_log10() + scale_y_log10() +
  scale_fill_viridis_c(option = "magma", transform = "log10") +
  labs(title = "b  Contig coverage", x = "Relative coverage, genome 1",
       y = "Relative coverage, genome 2", fill = "HGT records\nper bin")

prevalence <- read_csv(file.path(data, "gene_prevalence.csv"), show_col_types = FALSE) |>
  filter(total_genome_count >= 10)
bins <- seq(0, 1, length.out = 21)
counts <- count(prevalence, bin = cut(individual_gene_prev, bins, right = FALSE,
                                    include.lowest = TRUE, labels = FALSE), .drop = FALSE) |>
  filter(!is.na(bin)) |>
  mutate(x = (bins[bin] + 0.025) * 100, near_fixed = bin == 20)
c <- ggplot(counts, aes(x, n, fill = near_fixed)) +
  geom_col(width = 4.8, show.legend = FALSE) +
  scale_fill_manual(values = c("#B8BEC3", "#3B8F87")) +
  labs(title = "c  Sampled prevalence of HGT-linked genes", x = "Within-participant gene prevalence (%)",
       y = "Participant–gene–species records")

paired <- read_csv(file.path(data, "within_between_rates.csv"), show_col_types = FALSE) |>
  transmute(species_pair, group, rate = HGT / total) |>
  pivot_wider(names_from = group, values_from = rate) |>
  drop_na(within, between)
d <- ggplot(paired, aes(within, between)) +
  geom_bin_2d(bins = 35) +
  geom_abline(colour = "grey40", linetype = "dashed") +
  scale_fill_gradient(low = "#DEEBF7", high = "#08519C", transform = "log10") +
  scale_x_continuous(labels = scales::label_percent()) +
  scale_y_continuous(labels = scales::label_percent()) +
  coord_cartesian(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(title = "d  Within-person versus between-person sharing", x = "Within-person HGT rate",
       y = "Between-person HGT rate", fill = "Species pairs\nper bin")

ggsave(file.path(out, "extended01.pdf"), (a | b) / (c | d),
       width = 12, height = 8.3, device = cairo_pdf)

#!/usr/bin/env Rscript
# Crohn's disease, duration and matched control HGT curves.
data_dir <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "figure04")
out_dir <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(ggplot2)
library(patchwork)

overall <- read_csv(file.path(data_dir, "overall_rates.csv"), show_col_types = FALSE)
matched <- read_csv(file.path(data_dir, "matched_rates.csv"), show_col_types = FALSE)
duration <- read_csv(file.path(data_dir, "duration_rates.csv"), show_col_types = FALSE)
duration_fits <- read_csv(file.path(data_dir, "duration_draws.csv"), show_col_types = FALSE) |>
  filter(variant_id == "RISEUP__categorical__DiseaseDuration_ge15__unadjusted")
stopifnot(nrow(duration_fits) == 100, all(duration_fits$ok),
          setequal(duration_fits$downsampling_iteration, 1:100))

palette <- read_csv(file.path(data_dir, "palette.csv"), show_col_types = FALSE)
colors <- setNames(palette$hex, palette$group)
observed <- function(file) {
  draws <- read_csv(file.path(data_dir, file), show_col_types = FALSE) |>
    filter(iteration == 0)
  stopifnot(nrow(draws) == 20, all(draws$ok), setequal(draws$downsampling_iteration, 1:20))
  c(median(draws$OR), median(pchisq(draws$LRT, df = 1, lower.tail = FALSE)))
}

curve <- function(rates, labels, color_keys, results, y_max = NA_real_) {
  rates <- filter(rates, is.finite(phylogeny), phylogeny <= 2, is.finite(median_rate))
  bins <- seq(min(rates$phylogeny), max(rates$phylogeny), length.out = 31)
  binned <- rates |>
    mutate(bin = cut(phylogeny, bins, include.lowest = TRUE),
           group = factor(group, c("reference", "target"))) |>
    group_by(group, bin) |>
    summarise(distance = mean(phylogeny), rate = mean(median_rate), n = n(), .groups = "drop") |>
    filter(n >= 3)
  stopifnot(all(table(binned$group) >= 6))
  label <- sprintf("Downsampling OR = %.2f\nMedian P = %.3g", results[1], results[2])
  ggplot(binned, aes(distance, rate, color = group, fill = group)) +
    geom_smooth(method = "loess", formula = y ~ x, span = 1.2, alpha = 0.16, linewidth = 0.9) +
    scale_color_manual(values = unname(colors[color_keys]), labels = labels, name = NULL) +
    scale_fill_manual(values = unname(colors[color_keys]), labels = labels, name = NULL) +
    coord_cartesian(xlim = c(0, 2), ylim = c(0, y_max)) +
    annotate("text", x = -Inf, y = Inf, label = label, hjust = -0.035, vjust = 1.1, size = 3) +
    labs(x = "Phylogenetic distance", y = "Mean HGT rate (binned)") +
    theme_classic(base_size = 10) +
    theme(legend.position = "inside", legend.position.inside = c(0.98, 0.76),
          legend.justification.inside = c(1, 1), plot.tag = element_text(face = "bold"))
}

a <- curve(overall, c("Health controls", "Crohn’s disease"), c("nodisease", "cd"), observed("overall_draws.csv"))
b <- curve(duration, c("<15 years", "≥15 years"), c("short", "long"),
           c(median(duration_fits$OR), median(duration_fits$LRT_p)))
c <- curve(filter(matched, panel == "crohn_ge15_vs_matched_nodisease"),
           c("Matched health", "CD ≥15 years"), c("nodisease", "long"), observed("long_draws.csv"), 0.8)
d <- curve(filter(matched, panel == "crohn_lt15_vs_matched_nodisease"),
           c("Matched health", "CD <15 years"), c("nodisease", "short"), observed("short_draws.csv"), 0.8)

figure <- (a | b) / (c | d) + plot_annotation(tag_levels = "a")
ggsave(file.path(out_dir, "figure04.pdf"), figure, width = 297, height = 210,
       units = "mm", device = cairo_pdf)

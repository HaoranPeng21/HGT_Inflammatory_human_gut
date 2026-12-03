#!/usr/bin/env Rscript
# Ecological trait discovery, replication and trait-stratified HGT rates.
data_dir <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "figure03")
out_dir <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

library(dplyr)
library(readr)
library(ggplot2)
library(ggrepel)
library(patchwork)

discovery <- read_csv(file.path(data_dir, "discovery.csv"), show_col_types = FALSE)
replication <- read_csv(file.path(data_dir, "replication.csv"), show_col_types = FALSE)
pairs <- read_csv(
  file.path(data_dir, "dag3_species_pairs.csv"),
  col_types = cols_only(species_pair = col_character(), n_hgt_pairs = col_double(),
                        n_total_pairs = col_double(), phylogeny = col_double(),
                        gram_positive = col_character(), aerotolerant = col_character(),
                        presence_of_motility = col_character())
)
joint <- read_csv(file.path(data_dir, "gram_aerotolerance_tests.csv"), show_col_types = FALSE) |>
  filter(cohort == "DAG3")
motility <- read_csv(file.path(data_dir, "motility_tests.csv"), show_col_types = FALSE) |>
  filter(cohort == "DAG3")
stopifnot(nrow(discovery) == 24, nrow(replication) == 8,
          nrow(joint) == 1, nrow(motility) == 1)

traits <- c(gram_positive = "Gram stain", aerotolerant = "Aerotolerance",
            presence_of_motility = "Motility",
            enzyme_activity_alpha_galactosidase_ec3_2_1_22 = "Alpha-galactosidase",
            builds_acid_from_d_glucose = "Acid production from D-glucose")
discovery <- discovery |>
  mutate(label = if_else(trait_id %in% names(traits),
                         paste0(traits[trait_id], " (", plot_contrast, ")"), NA_character_))
common <- theme_classic(base_size = 8.5) +
  theme(plot.title = element_text(face = "bold", size = 10),
        plot.tag = element_text(face = "bold"), legend.position = "top")

a <- ggplot(discovery, aes(log2_OR, neg_log10_p)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey60") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = 0.35, color = "grey60") +
  geom_point(aes(fill = significance, shape = plot_contrast), color = "#303030", size = 2.5) +
  geom_text_repel(aes(label = label), seed = 31, size = 2.6, na.rm = TRUE,
                  max.overlaps = Inf, min.segment.length = 0) +
  scale_shape_manual(values = c("1v0" = 23, "2v0" = 21), guide = "none") +
  scale_fill_manual(values = c("FDR < 0.05" = "#C9557E", "Nominal P < 0.05" = "#D59A2B",
                              "P >= 0.05" = "#D4D9DC"), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21))) +
  scale_y_continuous(transform = scales::pseudo_log_trans(base = 10, sigma = 1),
                     breaks = c(0, 1, 10, 60)) +
  labs(title = "DAG3 discovery", x = expression(log[2]~"(odds ratio for HGT)"),
       y = expression(-log[10]~italic(P))) + common

trait_axis <- replication |> distinct(trait_y, contrast_label) |> arrange(trait_y)
b <- ggplot(replication, aes(y = y, color = cohort)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.35, color = "grey60") +
  geom_errorbar(data = subset(replication, estimable), aes(xmin = OR_lci, xmax = OR_uci),
                linewidth = 0.55, width = 0, orientation = "y") +
  geom_point(data = subset(replication, estimable), aes(x = OR, shape = cohort), size = 2.4) +
  geom_text(aes(x = 1.35, label = compact_result), hjust = 0, size = 2.4, show.legend = FALSE) +
  scale_x_log10(limits = c(0.005, 30), breaks = c(0.01, 0.03, 0.1, 0.3, 1)) +
  scale_y_continuous(breaks = trait_axis$trait_y, labels = trait_axis$contrast_label) +
  scale_color_manual(values = c(US = "#42AFC5", RISEUP = "#C9557E"), name = NULL) +
  scale_shape_manual(values = c(US = 17, RISEUP = 15), name = NULL) +
  labs(title = "Replication in US and RISEUP", x = "Odds ratio for HGT", y = NULL) + common

fmt <- function(or, p) sprintf("OR %.3f, P = %.2g", or, p)
texts <- c(
  paste0("Marginal ", fmt(joint$gram_single_OR, joint$gram_single_p_LRT), "\nAdjusted ",
         fmt(joint$gram_joint_OR, joint$p_gram_given_aero)),
  paste0("Marginal ", fmt(joint$aero_single_OR, joint$aero_single_p_LRT), "\nAdjusted ",
         fmt(joint$aero_joint_OR, joint$p_aero_given_gram)),
  paste0("1v0 adjusted ", fmt(motility$mot_adj_OR, motility$p_mot_given_gram_aero))
)

curve <- function(trait, levels, labels, annotation) {
  pooled <- pairs |>
    mutate(state = as.character(.data[[trait]])) |>
    filter(state %in% levels, is.finite(phylogeny)) |>
    group_by(species_pair) |>
    summarise(hgt = sum(n_hgt_pairs, na.rm = TRUE), total = sum(n_total_pairs, na.rm = TRUE),
              distance = first(phylogeny), state = first(state), .groups = "drop") |>
    filter(total >= 5, distance <= 2.05) |>
    mutate(rate = hgt / total, state = factor(state, levels))
  colors <- c("0" = "#397A9E", "1" = "#89C3D3", "2" = "#969DA1")
  ggplot(pooled, aes(distance, rate, color = state, fill = state)) +
    geom_smooth(method = "loess", formula = y ~ x, span = 1.2, linewidth = 0.8, alpha = 0.16) +
    scale_color_manual(values = colors, labels = labels, name = NULL) +
    scale_fill_manual(values = colors, labels = labels, name = NULL) +
    annotate("text", x = 0.02, y = 0.48, label = annotation, hjust = 0, vjust = 1, size = 2.35) +
    coord_cartesian(xlim = c(0, 2.05), ylim = c(0, 0.50)) +
    labs(title = traits[[trait]], x = "Phylogenetic distance", y = "Pooled HGT rate") + common
}

c <- curve("gram_positive", c("0", "2"), c("Both Gram-negative", "Both Gram-positive"), texts[1])
d <- curve("aerotolerant", c("0", "2"), c("Neither aerotolerant", "Both aerotolerant"), texts[2])
e <- curve("presence_of_motility", c("0", "1", "2"), c("Neither motile", "One motile", "Both motile"), texts[3])
figure <- ((a | b) / (c | d | e)) + plot_layout(heights = c(1.1, 1)) +
  plot_annotation(tag_levels = "a")

ggsave(file.path(out_dir, "figure03.pdf"), figure, width = 297, height = 210,
       units = "mm", device = cairo_pdf)

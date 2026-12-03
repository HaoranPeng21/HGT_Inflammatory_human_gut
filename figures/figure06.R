#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  library(readr)
})

data_dir <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "figure06")
out_dir <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
output <- file.path(out_dir, "figure06.pdf")

selected <- c("COG2764" = "PhnB", "COG0294" = "FolP", "COG0476" = "ThiF")
colors <- c(C = "#4DBBD5", H = "#00A087")
group_colors <- c("Healthy controls" = "#42AFC5", "CD" = "#C9557E")

hgt <- read_csv(file.path(data_dir, "panel_b_six_COG_candidates.csv"), show_col_types = FALSE) |>
  filter(COG %in% names(selected)) |>
  mutate(gene = factor(symbol, levels = rev(unname(selected))),
         p_label = paste0("P = ", formatC(median_LRT_P, digits = 2, format = "g")))
stopifnot(nrow(hgt) == 3, setequal(hgt$COG, names(selected)),
          all(hgt$symbol == selected[hgt$COG]))

abundance <- read_csv(file.path(data_dir, "panel_c_CD_vs_healthy.csv"), show_col_types = FALSE) |>
  filter(COG %in% names(selected)) |>
  mutate(gene = factor(symbol, levels = rev(unname(selected))),
         cohort_short = factor(if_else(cohort_order == 1, "1000IBD vs LLDeep", "Nielsen"),
                               levels = c("1000IBD vs LLDeep", "Nielsen")),
         fdr_stars = case_when(q < 0.01 ~ "**", q < 0.05 ~ "*", TRUE ~ ""))
stopifnot(nrow(abundance) == 6, !anyDuplicated(abundance[c("COG", "cohort_short")]),
          all(abundance$symbol == selected[abundance$COG]))

metabolites <- tibble::tribble(
  ~metabolite, ~display_label, ~pathway,
  "pterin", "Pterin", "Folate",
  "X5_2_Hydroxyethyl_4_methylthiazole", "HET", "Thiamine",
  "thiamin__Vitamin_B1", "Thiamine", "Thiamine",
  "hydroxymethylpyrimidine", "HMP", "Thiamine"
)
metabolite_results <- read_tsv(
  file.path(data_dir, "vitamin7_relative_abundance_preferred_adjusted.tsv"),
  show_col_types = FALSE
) |>
  inner_join(metabolites, by = "metabolite") |>
  mutate(display_label = factor(display_label, levels = rev(metabolites$display_label)),
         fdr_label = paste0("FDR = ", formatC(p_BH_seven_pathway, digits = 2, format = "g")))
stopifnot(nrow(metabolite_results) == 4, !anyDuplicated(metabolite_results$metabolite),
          all(is.finite(metabolite_results$p_BH_seven_pathway)))

values <- read_tsv(file.path(data_dir, "vitamin7_relative_abundance_normalized_values.tsv"),
                   show_col_types = FALSE)
metabolite_plot <- bind_rows(lapply(seq_len(nrow(metabolites)), function(i) {
  key <- metabolites$metabolite[[i]]
  signal <- log(values[[key]])
  scale <- IQR(signal, na.rm = TRUE)
  if (!is.finite(scale) || scale == 0) scale <- 1
  standardized <- (signal - median(signal, na.rm = TRUE)) / scale
  tibble::tibble(
    metabolite = key,
    display_label = metabolites$display_label[[i]],
    group = if_else(values$group == "Control", "Healthy controls", "CD"),
    display_value = pmax(pmin(standardized, 2.25), -2.25)
  )
})) |>
  filter(is.finite(display_value)) |>
  mutate(group = factor(group, levels = names(group_colors)),
         display_label = factor(display_label, levels = rev(metabolites$display_label)))

common <- theme_classic(base_size = 10, base_family = "Nimbus Sans") +
  theme(plot.title = element_text(face = "bold", size = 11),
        plot.tag = element_text(face = "bold", size = 12),
        axis.text = element_text(color = "#202629"),
        panel.grid.major.y = element_line(color = "#E8ECEF", linewidth = 0.3),
        plot.margin = margin(6, 9, 6, 6))

p_hgt <- ggplot(hgt, aes(median_OR, gene, color = category)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.45, color = "#747D83") +
  geom_errorbar(aes(xmin = OR_q25, xmax = OR_q75), orientation = "y",
                width = 0.13, linewidth = 0.65) +
  geom_point(size = 2.9) +
  geom_text(aes(x = 15, label = p_label), hjust = 0, color = "#202629",
            size = 3, family = "Nimbus Sans") +
  scale_color_manual(values = colors) +
  scale_x_log10(breaks = c(1, 2, 4, 8, 16, 32), limits = c(0.9, 37)) +
  labs(title = "HGT association with Crohn’s disease", subtitle = "Median LRT P across downsampling runs",
       x = "Median downsampling OR",
       y = NULL) +
  common + theme(legend.position = "none")

abundance_position <- position_dodge(width = 0.52, orientation = "y")
p_abundance <- ggplot(abundance, aes(effect, gene, shape = cohort_short, color = cohort_short)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.45, color = "#747D83") +
  geom_errorbar(aes(xmin = low, xmax = high), orientation = "y",
                width = 0.12, linewidth = 0.65, position = abundance_position) +
  geom_point(size = 2.9, position = abundance_position) +
  geom_text(aes(x = high, label = fdr_stars), hjust = -0.3,
            position = abundance_position, show.legend = FALSE, size = 3.2) +
  scale_shape_manual(values = c(16, 17)) +
  scale_color_manual(values = c("#297B8C", "#704C86")) +
  scale_x_continuous(expand = expansion(mult = c(0.06, 0.15))) +
  expand_limits(x = 0) +
  labs(title = "Metagenomic abundance", x = "Cliff’s delta (CD minus healthy)",
       y = NULL, color = NULL, shape = NULL) +
  common + theme(legend.position = "top", legend.justification = "left")

p_metabolites <- ggplot(metabolite_plot, aes(display_value, display_label, fill = group)) +
  geom_vline(xintercept = 0, linewidth = 0.35, color = "#747D83") +
  geom_boxplot(width = 0.55, outlier.size = 0.45, linewidth = 0.36,
               alpha = 0.74, position = position_dodge(0.64)) +
  geom_text(data = metabolite_results, aes(x = 2.45, y = display_label, label = fdr_label),
            inherit.aes = FALSE, hjust = 0, size = 3, family = "Nimbus Sans") +
  scale_fill_manual(values = group_colors) +
  scale_x_continuous(breaks = -2:2, limits = c(-2.48, 3.35)) +
  labs(title = "Folate- and thiamine-pathway metabolites", y = NULL, fill = NULL,
       x = "Standardized log relative abundance") +
  common + theme(legend.position = "top", legend.justification = "left")

figure <- ((p_hgt | p_abundance) / p_metabolites) +
  plot_layout(heights = c(0.92, 1.08)) +
  plot_annotation(tag_levels = list(c("a", "b", "c")))
ggsave(output, figure, width = 297, height = 210, units = "mm", device = cairo_pdf)

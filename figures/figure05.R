# HGT rates, plasmids and a phage-derived element
library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)
library(tidyr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "figure05")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))
cohort_colours <- c(Healthy = "#45AFC4", Crohn = "#C9557E")

cohort_boxes <- function() {
  list(geom_boxplot(aes(fill = cohort), width = 0.32, alpha = 0.55, outlier.shape = NA),
       geom_point(aes(colour = cohort), size = 0.65, alpha = 0.35,
                  position = position_jitter(width = 0.1, height = 0, seed = 5100)),
       scale_fill_manual(values = cohort_colours), scale_colour_manual(values = cohort_colours),
       theme(legend.position = "none"))
}

rates <- read_csv(file.path(data, "panel_A_within_by_type_plot_data.csv"), show_col_types = FALSE) |>
  filter(mode %in% c("within_Health", "within_IBD")) |>
  transmute(Type, Species_Pair, cohort = factor(if_else(mode == "within_Health", "Healthy", "Crohn"),
                                              names(cohort_colours)), median_HGT_rate) |>
  group_by(Type, Species_Pair) |>
  filter(n() == 2, all(is.finite(median_HGT_rate))) |>
  ungroup()
tests <- read_csv(file.path(data, "panel_A_within_directional_permutation_statistics.csv"), show_col_types = FALSE)
mechanisms <- c("Plasmid", "Phage", "Chromosomal")
paired <- lapply(seq_along(mechanisms), function(i) {
  subset <- filter(rates, Type == mechanisms[i])
  pval <- tests$p[match(mechanisms[i], tests$Type)]
  stopifnot(n_distinct(subset$Species_Pair) == 185)
  ggplot(subset, aes(cohort, median_HGT_rate)) +
    geom_line(aes(group = Species_Pair), colour = "grey84", linewidth = 0.28) +
    cohort_boxes() +
    annotate("text", x = 1.5, y = 1.05, label = sprintf("Permutation P=%.3f", pval), size = 3) +
    coord_cartesian(ylim = c(0, 1.09)) +
    labs(title = c("Plasmid", "Phage", "Chromosomal residual")[i], x = NULL, y = "Median HGT rate")
})

pairs <- read_csv(file.path(data, "panel_B_phylogeny_health_IBD_plot_data.csv"), show_col_types = FALSE) |>
  filter(Type == "Plasmid")
points <- pivot_longer(pairs, c(within_Health, within_IBD), names_to = "cohort", values_to = "rate") |>
  mutate(cohort = if_else(cohort == "within_Health", "Healthy", "Crohn"))
d <- ggplot(pairs, aes(Average_Distance)) +
  geom_linerange(aes(ymin = pmin(within_Health, within_IBD), ymax = pmax(within_Health, within_IBD)),
                 colour = "grey80", linewidth = 0.32) +
  geom_point(data = points, aes(y = rate, colour = cohort), size = 1) +
  scale_colour_manual(values = cohort_colours, breaks = names(cohort_colours)) +
  labs(title = "Long-distance plasmid-linked HGT", x = "Species-pair phylogenetic distance",
       y = "Median HGT rate", colour = NULL) +
  theme(legend.position = "bottom")

plasmids <- read_csv(file.path(data, "panel_B_circular_plasmid_representatives.csv"), show_col_types = FALSE) |>
  mutate(module = factor(rep_label, levels = rep_label),
         label = sprintf("%s bp\nn=%d", scales::comma(length), n_members))
genes <- read_csv(file.path(data, "panel_B_circular_plasmid_gene_annotations.csv"), show_col_types = FALSE) |>
  inner_join(select(plasmids, rep_label, length, module), by = c("locus_id" = "rep_label"))
gene_colours <- c(Replication = "#3E8F7F", Mobilization = "#4E79A7",
                  Conjugation = "#D79A2B", "Accessory / membrane" = "#98A2A7")
arcs <- bind_rows(lapply(seq_len(nrow(genes)), function(i) {
  gene <- genes[i, ]
  angle <- seq(gene$start, gene$end + 1, length.out = 30) / gene$length * 2 * pi
  data.frame(x = c(cos(angle), 0.74 * cos(rev(angle))),
             y = c(sin(angle), 0.74 * sin(rev(angle))),
             gene = i, module = gene$module, class = gene$class)
}))
e <- ggplot(arcs, aes(x, y, group = gene, fill = class)) +
  geom_polygon() +
  geom_text(data = plasmids, aes(label = label), x = 0, y = 0, inherit.aes = FALSE, size = 3) +
  facet_wrap(~module, nrow = 1) + coord_equal() +
  scale_fill_manual(values = gene_colours, na.value = "grey65") +
  guides(fill = guide_legend(nrow = 2)) +
  labs(title = "Circular plasmids", fill = NULL) +
  theme_void(base_size = 9) +
  theme(strip.text = element_blank(), legend.position = "bottom")

depth <- read_csv(file.path(data, "panel_B_module_depth_plot_data.csv"), show_col_types = FALSE) |>
  filter(Cohort %in% c("DAG3", "RISEUP")) |>
  mutate(cohort = factor(if_else(Cohort == "DAG3", "Healthy", "Crohn"), names(cohort_colours)))
depth_tests <- read_csv(file.path(data, "panel_B_module_depth_statistics.csv"), show_col_types = FALSE)
f <- ggplot(depth, aes(cohort, contig_depth)) +
  cohort_boxes() +
  geom_text(data = depth_tests, aes(label = sprintf("P=%.2g", p_wilcox)),
            x = 1.5, y = Inf, vjust = 1.2, inherit.aes = FALSE, size = 2.8) +
  facet_wrap(~module, nrow = 1) +
  scale_y_log10(expand = expansion(mult = c(0.06, 0.19))) +
  labs(title = "Plasmid copy number", x = NULL, y = "Contig depth")

fragments <- read_csv(file.path(data, "panel_C_phage_fragment_length_phylogeny_by_cohort.csv"),
                      show_col_types = FALSE) |>
  filter(Cohort == "IBD")
g <- ggplot(fragments, aes(phylogenetic_distance, fragment_length_kb)) +
  geom_point(colour = cohort_colours[["Crohn"]], alpha = 0.4, size = 1) +
  geom_point(data = filter(fragments, abs(fragment_length_kb - 118.076) <= 0.0005),
             shape = 18, colour = "#D79A2B", size = 2.8) +
  labs(title = "Phage-associated HGT", x = "Species-pair phylogenetic distance",
       y = "Transferred fragment length (kb)")

cds <- read_csv(file.path(data, "panel_C_118kb_phold_gene_annotations.csv"), show_col_types = FALSE) |>
  mutate(x = if_else(strand == "+", pmin(start, end), pmax(start, end)) / 1000,
         xend = if_else(strand == "+", pmax(start, end), pmin(start, end)) / 1000)
blocks <- data.frame(start = c(0, 33.944, 46.013), end = c(33.944, 46.013, 118.076),
                     label = c("Phage block 1", "Cassette", "Phage block 2"),
                     colour = c("#DDEAF2", "#F5E3B7", "#DDEAF2"))
h <- ggplot() +
  geom_rect(data = blocks, aes(xmin = start, xmax = end, fill = colour), ymin = 0.28, ymax = 0.78) +
  geom_segment(data = cds, aes(x, xend = xend), y = 0.54, yend = 0.54, colour = "#2C5579",
               arrow = grid::arrow(length = grid::unit(0.4, "mm"), type = "closed")) +
  geom_text(data = blocks, aes(x = (start + end) / 2, label = label), y = 0.2, size = 2.4) +
  scale_fill_identity() + scale_y_continuous(breaks = NULL, limits = c(0, 1)) +
  scale_x_continuous(limits = c(0, 118.1), expand = expansion()) +
  labs(title = "118.1-kb composite element", x = "Position (kb)", y = NULL)

abundance <- read_tsv(file.path(data, "118kb_composite_sample_abundance.tsv"), show_col_types = FALSE) |>
  filter(detected_70, group %in% c("Healthy", "IBD")) |>
  mutate(cohort = factor(if_else(group == "Healthy", "Healthy", "Crohn"), names(cohort_colours)))
counts <- table(abundance$cohort)
stopifnot(all(counts == c(469, 148)))
p_abundance <- wilcox.test(composite_RPKM ~ cohort, data = abundance, exact = FALSE)$p.value
i <- ggplot(abundance, aes(cohort, composite_RPKM)) +
  cohort_boxes() +
  annotate("text", x = 1.5, y = Inf, label = sprintf("P=%.2g", p_abundance), vjust = 1.1, size = 3) +
  scale_x_discrete(labels = paste0(names(counts), "\nn=", counts)) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.15))) +
  labs(title = "Element abundance among carriers", x = NULL, y = "Composite-element RPKM")

figure <- wrap_plots(c(paired, list(d, e, f, g, h, i)), ncol = 3) +
  plot_annotation(tag_levels = "a")
ggsave(file.path(out, "figure05.pdf"), figure, width = 12.5, height = 9, device = cairo_pdf)

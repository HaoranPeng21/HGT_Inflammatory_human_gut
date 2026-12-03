# Pangenome associations and species abundance
library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "figure07")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 9))

species <- c("Escherichia coli (66_5)", "Bacteroides uniformis (48_2)",
             "Parabacteroides distasonis (45_1)", "Bacteroides fragilis (32_1)",
             "Bifidobacterium adolescentis (335_1)", "Bifidobacterium longum (338_1)",
             "Eggerthella lenta (326_1)", "Bifidobacterium pseudocatenulatum (334_1)")
short <- c("E. coli", "B. uniformis", "P. distasonis", "B. fragilis",
           "B. adolescentis", "B. longum", "E. lenta", "B. pseudocatenulatum")
colours <- c("IBD enriched" = "#C9557E", "Health enriched" = "#42AFC5")
classes <- c("Non-significant" = "#98A2A7", "Health-associated" = "#42AFC5",
             "Crohn-associated" = "#C9557E")
bars <- read_tsv(file.path(data, "Figure_1A_horizontal_bar_source_data.tsv"), show_col_types = FALSE) |>
  mutate(association_class = recode(association_class, "IBD-associated" = "Crohn-associated"),
         species = factor(short[match(species_label, .env$species)], rev(short)),
         label = paste0(sprintf("%.1f%% · %s", hgt_percent, scales::comma(hgt_genes)),
                        if_else(is.na(significance) | significance == "", "", paste("", significance))))
a <- lapply(seq_along(classes), function(i) {
  group <- names(classes)[i]
  p <- ggplot(filter(bars, association_class == group), aes(hgt_percent, species)) +
    geom_col(width = 0.56, fill = classes[[i]]) +
    geom_text(aes(label = label), hjust = -0.07, size = 2.45) +
    scale_x_continuous(limits = c(0, 76)) +
    labs(title = paste0(if (i == 1) "a  " else "", group), x = "HGT-linked fraction (%)", y = NULL)
  if (i > 1) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
})

effects <- read_tsv(file.path(data, "Figure_source_data_cohort_effects.tsv"), show_col_types = FALSE) |>
  mutate(species_label = paste0(species, " (", cluster, ")"),
         row = match(species_label, rev(.env$species)),
         y = row + if_else(cohort == "1000IBD", 0.15, -0.15),
         colour = case_when(!significant ~ "grey55", effect > 0 ~ colours[[1]], TRUE ~ colours[[2]]))
meta <- read_tsv(file.path(data, "Figure_source_data_two_cohort_meta.tsv"), show_col_types = FALSE) |>
  mutate(y = match(species_label, rev(.env$species)),
         p = if_else(pvalue < 0.001, sprintf("%.1e", pvalue), sub("^0", "", sprintf("%.3f", pvalue))),
         label = paste0("meta P=", p))
b <- ggplot(effects, aes(effect, y, colour = colour)) +
  geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.35) +
  geom_segment(aes(x = lower, xend = upper, yend = y), linewidth = 0.55) +
  geom_point(aes(shape = cohort), size = 1.7) +
  geom_text(data = meta, aes(x = 2, y = y, label = label), inherit.aes = FALSE,
            hjust = 0, size = 2.55) +
  scale_colour_identity() + scale_shape_manual(values = c("1000IBD" = 16, Nielsen = 17)) +
  scale_y_continuous(breaks = seq_along(short), labels = rev(short)) +
  coord_cartesian(xlim = c(-1.5, 3.65)) +
  labs(title = "b  Species abundance", x = "CLR effect (Crohn − healthy)", y = NULL, shape = NULL) +
  theme(legend.position = "bottom")

points <- read_tsv(file.path(data, "Figure_source_data_all_COGs.tsv"), show_col_types = FALSE) |>
  mutate(association = if_else(is_fdr05, direction, "Non-significant"))
top_genes <- read_tsv(file.path(data, "Table_top20_HGT_overlap_genes.tsv"), show_col_types = FALSE) |>
  filter(rank <= 12) |>
  select(species, gene)
cutoffs <- read_tsv(file.path(data, "Figure_source_data_cutoffs.tsv"), show_col_types = FALSE)
targets <- c("Bacteroides_fragilis__32_1", "Bacteroides_uniformis__48_2",
             "Bifidobacterium_adolescentis__335_1")
titles <- c("c  B. fragilis", "B. uniformis", "B. adolescentis")
volcano <- lapply(seq_along(targets), function(i) {
  z <- filter(points, species == targets[i])
  top <- semi_join(z, top_genes, by = c("species", "gene"))
  stopifnot(nrow(top) == 12)
  ggplot(z, aes(beta, log10p)) +
    geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.35) +
    geom_hline(data = filter(cutoffs, species == targets[i]),
               aes(yintercept = log10p, linetype = cutoff), colour = "grey55", linewidth = 0.35) +
    geom_point(aes(colour = association, shape = is_hgt_overlap), size = 0.58, alpha = 0.55) +
    geom_point(data = top, aes(fill = direction), shape = 23, size = 1.8, stroke = 0.25, colour = "grey25") +
    scale_colour_manual(values = c(colours, "Non-significant" = "#D2D7D9"),
                        breaks = names(colours), labels = c("Crohn-associated", "Health-associated")) +
    scale_fill_manual(values = colours, guide = "none") +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), breaks = TRUE, labels = "HGT-linked") +
    scale_linetype_manual(values = c("Top 50" = "dashed", "FDR 0.05" = "dotted"), guide = "none") +
    guides(colour = guide_legend(override.aes = list(size = 2)),
           shape = guide_legend(override.aes = list(size = 2))) +
    coord_cartesian(xlim = c(-8, 10)) +
    labs(title = titles[i], x = "Gene-family effect",
         y = if (i == 1) expression(-log[10]~"LRT P") else NULL, colour = NULL, shape = NULL) +
    theme(legend.position = if (i == 3) "bottom" else "none", legend.box = "vertical")
})
bottom <- wrap_plots(c(list(b), volcano), nrow = 1, widths = c(1.65, 1, 1, 1))
figure <- wrap_plots(a, nrow = 1) / bottom + plot_layout(heights = c(0.85, 1))
ggsave(file.path(out, "figure07.pdf"), figure, width = 13, height = 9, device = cairo_pdf)

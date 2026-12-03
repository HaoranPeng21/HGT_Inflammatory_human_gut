# HGT-linked clusters across pangenome partitions
library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "extended06")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

species <- c("Escherichia coli (66_5)", "Bacteroides uniformis (48_2)",
             "Parabacteroides distasonis (45_1)", "Bacteroides fragilis (32_1)",
             "Bifidobacterium adolescentis (335_1)", "Bifidobacterium longum (338_1)",
             "Eggerthella lenta (326_1)", "Bifidobacterium pseudocatenulatum (334_1)")
short <- c("E. coli (66_5)", "B. uniformis (48_2)", "P. distasonis (45_1)", "B. fragilis (32_1)",
           "B. adolescentis (335_1)", "B. longum (338_1)", "E. lenta (326_1)", "B. pseudocat. (334_1)")
counts <- read_tsv(file.path(data, "partition_counts.tsv"), show_col_types = FALSE) |>
  mutate(species = factor(short[match(species_label.x, .env$species)], rev(short)),
         label = sprintf("%s/%s (%.2g%%)%s",
                         scales::comma(hgt_genes), scales::comma(total_genes),
                         hgt_percent_within_partition,
                         if_else(is.na(significance) | significance == "", "", paste("", significance))))
partitions <- c("Core (>90%)", "Shell (10–90%)", "Cloud (<10%)")
colours <- c("#43AFC4", "#D9A035", "#79B99B")
limits <- c(20, 1500, 8200)
panels <- lapply(seq_along(partitions), function(i) {
  p <- ggplot(filter(counts, pangenome_partition == partitions[i]), aes(hgt_genes, species)) +
    geom_col(fill = colours[i], width = 0.56) +
    geom_text(aes(label = label), hjust = -0.06, size = 2.75) +
    scale_x_continuous(labels = scales::label_comma()) +
    coord_cartesian(xlim = c(0, limits[i])) +
    labs(title = partitions[i], x = "HGT-linked cluster count", y = NULL) +
    theme_classic(base_size = 10)
  if (i > 1) p <- p + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())
  p
})
figure <- wrap_plots(panels, nrow = 1) +
  plot_annotation(title = "HGT-linked gene clusters across pangenome partitions",
                  subtitle = "Labels show HGT-linked and total clusters after skani-0.9999 genome deduplication.")
ggsave(file.path(out, "extended06.pdf"), figure, width = 12, height = 4.8, device = cairo_pdf)

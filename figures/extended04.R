# Reference annotations, alignment differences and contig context
library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "extended04")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))

genes <- read_csv(file.path(data, "reference_cds.csv"), show_col_types = FALSE) |>
  mutate(x = if_else(strand == "+", pmin(start, end), pmax(start, end)) / 1000,
         xend = if_else(strand == "+", pmax(start, end), pmin(start, end)) / 1000)
blocks <- data.frame(start = c(0, 33.944, 46.013), end = c(33.944, 46.013, 118.076),
                     label = c("Phage block 1", "Cassette", "Phage block 2"),
                     colour = c("#DDEAF2", "#F5E3B7", "#DDEAF2"))
a <- ggplot() +
  geom_rect(data = blocks, aes(xmin = start, xmax = end, fill = colour), ymin = 0.25, ymax = 0.75) +
  geom_segment(data = genes, aes(x, xend = xend), y = 0.52, yend = 0.52, colour = "#2C5579",
               arrow = grid::arrow(length = grid::unit(0.45, "mm"), type = "closed")) +
  geom_text(data = blocks, aes(x = (start + end) / 2, label = label), y = 0.18, size = 2.65) +
  scale_fill_identity() + scale_y_continuous(breaks = NULL, limits = c(0, 1)) +
  scale_x_continuous(limits = c(0, 118.1), expand = expansion()) +
  labs(title = "a  Reference architecture", x = "Position (kb)", y = NULL)

carriers <- read_csv(file.path(data, "figure_99pct_element_plot_rows.csv"), show_col_types = FALSE) |>
  arrange(plot_rank)
stopifnot(nrow(carriers) == 26, n_distinct(carriers$species) == 11, sum(carriers$is_exact) == 3)
windows <- read_csv(file.path(data, "figure_99pct_element_alignment_1kb_windows.csv"), show_col_types = FALSE)
b <- ggplot(windows, aes(bin_mid_kb, plot_rank, fill = difference_bases)) +
  geom_tile(width = 1, height = 1) +
  scale_fill_gradientn(colours = c("#FFFFE5", "#FECB65", "#B14A07", "#641F07"),
                       limits = c(0, 65), oob = scales::squish, na.value = "white") +
  scale_x_continuous(expand = expansion()) +
  scale_y_reverse(breaks = carriers$plot_rank, labels = carriers$species_label,
                  limits = c(max(carriers$plot_rank) + 0.5, min(carriers$plot_rank) - 0.5),
                  expand = expansion()) +
  labs(title = "b  Alignment differences", x = "Reference position (kb)",
       y = NULL, fill = "Nonmatch / indel bases per 1 kb")

calls <- read_csv(file.path(data, "figure_99pct_carrier_genomad_regions.csv"), show_col_types = FALSE) |>
  inner_join(select(carriers, genome_id, plot_rank), by = "genome_id")
c <- ggplot(carriers, aes(y = plot_rank)) +
  geom_segment(aes(xend = contig_length_bp / 1000, yend = plot_rank, colour = "Contig"), x = 0, linewidth = 1.2) +
  geom_segment(aes(element_start_1based / 1000, xend = element_end_1based / 1000,
                   yend = plot_rank, colour = "Element"), linewidth = 1.2) +
  geom_segment(data = calls, aes(region_start_1based / 1000, xend = region_end_1based / 1000,
                                 y = plot_rank + 0.22, yend = plot_rank + 0.22,
                                 colour = "geNomad call"), linewidth = 0.45) +
  geom_text(aes(contig_length_bp / 1000 + 4, label = identity_label), hjust = 0, size = 2.5) +
  scale_colour_manual(values = c(Contig = "#CCD2D5", Element = "#6C9ABF", "geNomad call" = "#294F7B")) +
  scale_y_reverse(breaks = NULL, limits = c(max(carriers$plot_rank) + 0.5, min(carriers$plot_rank) - 0.5),
                  expand = expansion()) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.13))) +
  labs(title = "c  Contig context", x = "Position on assembled contig (kb)", y = NULL, colour = NULL)

figure <- (a + plot_spacer()) / (b + c) +
  plot_layout(heights = c(1, 3), guides = "collect") +
  plot_annotation(title = "118.1-kb element in 26 carriers from 11 species") &
  theme(legend.position = "bottom")
ggsave(file.path(out, "extended04.pdf"), figure, width = 12, height = 8, device = cairo_pdf)

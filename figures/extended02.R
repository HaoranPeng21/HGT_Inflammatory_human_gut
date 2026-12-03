# Household strain transmission and HGT
library(ggplot2)
library(patchwork)
library(readr)
library(dplyr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "extended02")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
theme_set(theme_classic(base_size = 10))

groups <- c("Within family", "Between families")
group_colours <- setNames(c("#AE3C6A", "#177B91"), groups)

rate_plot <- function(within, between, title, xlab) {
  limits <- vapply(list(within, between), quantile, numeric(3),
                   probs = c(0.025, 0.5, 0.975), na.rm = TRUE) * 100
  rates <- data.frame(group = factor(groups, rev(groups)),
                      low = limits[1, ], median = limits[2, ], high = limits[3, ])
  ggplot(rates, aes(median, group)) +
    geom_col(aes(fill = group), width = 0.52, show.legend = FALSE) +
    geom_errorbar(aes(xmin = low, xmax = high), orientation = "y", width = 0.18) +
    geom_text(aes(x = high, label = sprintf("%.2f%%", median)), hjust = -0.15, size = 3) +
    scale_fill_manual(values = group_colours) +
    scale_x_continuous(limits = c(0, max(rates$high) * 1.28)) +
    labs(title = title, x = xlab, y = NULL)
}

st <- read_tsv(file.path(data, "Table_S6_ST_downsampling_iterations.tsv"), show_col_types = FALSE)
hgt <- read_tsv(file.path(data, "Table_S3_downsampling_iterations.tsv"), show_col_types = FALSE) |>
  filter(analysis == "species_pair_ST_associated_HGT_occurrence")
a <- rate_plot(st$within_rate, st$between_rate, "a  Strain transmission (ST)",
               "Directional exposures with ANI ≥99.5% (%)")
a2 <- rate_plot(hgt$within_raw_rate, hgt$between_raw_rate, "ST-associated HGT",
                "Positive person dyad × species-pair cells (%)")

categories <- c("Specific-ST-associated" = "ST-associated",
                "Confirmed non-ST" = "Confirmed non-ST", "ANI-unknown" = "ANI unavailable")
composition <- read_tsv(file.path(data, "Table_S7_HGT_composition_summary.tsv"), show_col_types = FALSE) |>
  mutate(group = factor(groups[match(group, c("within", "between"))], rev(groups)),
         category = factor(categories[category], levels = unname(categories)),
         percent = 100 * median)
b <- ggplot(composition, aes(percent, group, fill = category)) +
  geom_col(position = position_stack(reverse = TRUE), width = 0.55) +
  geom_text(aes(label = sprintf("%.1f%%", percent)),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.8) +
  scale_fill_manual(values = c("#D3809F", "#9EADB7", "#DBE1E5")) +
  labs(title = "b  HGT composition", x = "HGT-positive genome pairs (%)", y = NULL, fill = NULL) +
  theme(legend.position = "bottom")

labels <- c("Strain transmission (ANI >=99.5%)" = "Strain transmission",
            "Overall HGT occurrence" = "Overall HGT",
            "Specific-ST-associated HGT occurrence" = "ST-associated HGT",
            "Specific-ST share among ANI-classifiable HGT" = "ST share of classifiable HGT",
            "Strict ANI-classifiable non-ST HGT occurrence" = "Classifiable non-ST")
effects <- read_tsv(file.path(data, "Table_1_headline_results.tsv"), show_col_types = FALSE) |>
  filter(outcome %in% names(labels)) |>
  mutate(label = factor(labels[outcome], levels = rev(unname(labels))))
c <- ggplot(effects, aes(downsampling_median_effect, label)) +
  geom_vline(xintercept = 1, colour = "grey60", linetype = "dashed") +
  geom_errorbar(aes(xmin = downsampling_q025, xmax = downsampling_q975),
                orientation = "y", width = 0.15, colour = group_colours[[1]]) +
  geom_point(colour = group_colours[[1]]) +
  geom_text(aes(x = downsampling_q975, label = sprintf("P = %.2g", full_permutation_p_two_sided)),
            hjust = -0.12, size = 2.8) +
  scale_x_continuous(transform = "log2", breaks = c(0.5, 1, 2, 4, 8), limits = c(0.5, 13)) +
  labs(title = "c  Within-family effects", x = "Rate ratio (ST) or odds ratio (HGT)", y = NULL)

figure <- (a | a2) / (b | c) +
  plot_annotation(title = "Household strain transmission and HGT (44 individuals in 21 households)")
ggsave(file.path(out, "extended02.pdf"), figure, width = 11.5, height = 6.5, device = cairo_pdf)

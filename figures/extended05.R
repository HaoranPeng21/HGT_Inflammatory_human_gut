# Participant-label permutation tests for all 32 C/H COGs
library(ggplot2)
library(dplyr)
library(readr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "extended05")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

tests <- read_csv(file.path(data, "supplement_all_32_COG_permutation.csv"), show_col_types = FALSE) |>
  arrange(perm_p_LRT_undirected, cog_id) |>
  mutate(label = factor(display_label, levels = rev(display_label)),
         group = case_when(!finite_permutation ~ "Sparse", selected_candidate ~ category, TRUE ~ "Other"),
         score = -log10(if_else(finite_permutation, perm_p_LRT_undirected, 1)),
         p_label = case_when(!finite_permutation ~ "",
                             perm_p_LRT_undirected < 0.1 ~ sprintf("P=%.3f", perm_p_LRT_undirected),
                             TRUE ~ sprintf("P=%.2f", perm_p_LRT_undirected)))
stopifnot(nrow(tests) == 32, sum(tests$finite_permutation) == 20)

p <- ggplot(tests, aes(score, label)) +
  geom_vline(xintercept = -log10(0.05), linetype = "dashed", colour = "grey60") +
  geom_segment(aes(x = 0, xend = score, yend = label), colour = "#D9DEE1") +
  geom_point(aes(colour = group), size = 2) +
  geom_text(aes(label = p_label), hjust = -0.14, size = 2.8) +
  scale_colour_manual(values = c(C = "#4DBBD5", H = "#00A087", Other = "#858585", Sparse = "#C2C2C2")) +
  scale_x_continuous(limits = c(0, max(tests$score) + 0.55)) +
  labs(title = "Participant-label permutation tests for all 32 COGs",
       x = expression(-log[10]~"empirical permutation P"), y = NULL, colour = NULL) +
  theme_classic() + theme(legend.position = "bottom")
ggsave(file.path(out, "extended05.pdf"), p, width = 11, height = 12, device = cairo_pdf)

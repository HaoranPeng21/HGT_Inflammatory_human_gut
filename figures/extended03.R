# Cohort-specific HGT networks
library(readr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "extended03")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

nodes <- read_csv(file.path(data, "nodes.csv"),
                  col_types = cols(secondary_cluster = col_character()), show_col_types = FALSE)
nodes$x <- nodes$x - mean(range(nodes$x))
nodes$y <- nodes$y - mean(range(nodes$y))
cohorts <- c(DAG3 = "DAG3", RISEUP = "1000IBD", US = "US")
expected <- c(246, 75, 199)
positions <- rbind(Bacteroidota = c(-5.6, 1.8), Bacillota = c(-0.6, 5.15),
                   Actinomycetota = c(2.1, 2.45), Pseudomonadota = c(2, -4.25))

cairo_pdf(file.path(out, "extended03.pdf"), width = 11.69, height = 8.27)
layout(rbind(1:3, rep(4, 3)), heights = c(1, 0.13))
par(mar = c(0, 0.3, 2, 0.3))
for (i in seq_along(cohorts)) {
  cohort <- names(cohorts)[i]
  edges <- read_csv(file.path(data, paste0(cohort, "_edges.csv")),
                    col_types = cols(species_1 = col_character(), species_2 = col_character()),
                    show_col_types = FALSE)
  from <- match(edges$species_1, nodes$secondary_cluster)
  to <- match(edges$species_2, nodes$secondary_cluster)
  stopifnot(nrow(edges) == expected[i], !anyNA(from), !anyNA(to))
  present <- nodes[[paste0("present_", cohort)]]
  connected <- nodes[[paste0("connected_", cohort)]]
  hubs <- nodes[which(nodes[[paste0("phylum_degree_rank_", cohort)]] == 1), ]
  colour <- ifelse(edges$phylum_1 == edges$phylum_2, nodes$phylum_color[from], "#C7C7C7")
  plot.new()
  plot.window(xlim = c(-6.1, 6.1), ylim = c(-5.7, 6.05), asp = 1)
  segments(nodes$x[from], nodes$y[from], nodes$x[to], nodes$y[to],
           col = adjustcolor(colour, alpha.f = 0.5), lwd = 0.75)
  points(nodes$x, nodes$y, pch = 16, cex = 0.35,
         col = adjustcolor(nodes$phylum_color, alpha.f = 0.18))
  points(nodes$x[present], nodes$y[present], pch = 16, cex = 0.45,
         col = nodes$phylum_color[present])
  points(nodes$x[connected], nodes$y[connected], pch = 21, cex = 0.58,
         bg = nodes$phylum_color[connected], col = "#222222", lwd = 0.45)
  points(hubs$x, hubs$y, pch = 21, cex = 1.05, bg = hubs$phylum_color, col = "#222222")
  labels <- positions[hubs$Phylum, , drop = FALSE]
  segments(hubs$x, hubs$y, labels[, 1], labels[, 2], col = "#566471", lwd = 0.55)
  text(labels[, 1], labels[, 2], sub(" ", "\n", hubs$representative_Jay_Species, fixed = TRUE),
       pos = 4, cex = 0.68, font = 3)
  title(sprintf("%s\n%d sp. · %d conn. · %d edges",
                cohorts[i], sum(present), sum(connected), nrow(edges)), cex.main = 0.97)
}
par(mar = rep(0, 4))
plot.new()
phyla <- unique(nodes[c("Phylum", "phylum_color")])
legend("center", c(phyla$Phylum, "Top degree / phylum"), ncol = 4, bty = "n", pch = 21,
       pt.bg = c(phyla$phylum_color, "white"), cex = 0.8)
invisible(dev.off())

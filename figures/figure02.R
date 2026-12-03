# Phylogeny, COG enrichment and pooled network
library(ape)
library(readr)

data <- file.path(Sys.getenv("HGT_DATA_DIR", "data"), "figure02")
out <- Sys.getenv("HGT_OUTPUT_DIR", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

phyla <- c(Bacteroidota = "#F3C46B", Bacillota = "#C9B6FF",
           Actinomycetota = "#7FD3E6", Pseudomonadota = "#F28CB1",
           Desulfobacterota = "#8FD19E", Fusobacteriota = "#F6A66A")
rings <- c(plasmid = "#8FB389", HGT_within = "#82A8D8")

draw_tree <- function() {
  meta <- read_csv(file.path(data, "tree_annotations.csv"), show_col_types = FALSE)
  meta$tip <- sub("\\.fa$", "", trimws(meta$Genome_file))
  meta <- meta[!duplicated(meta$tip), ]
  tree <- read.tree(file.path(data, "bac120.tree"))
  tree$tip.label <- sub("\\.fa$", "", gsub("^'|'$", "", tree$tip.label))
  tree <- reorder.phylo(keep.tip(tree, intersect(tree$tip.label, meta$tip)), order = "postorder")
  meta <- meta[match(tree$tip.label, meta$tip), ]
  n <- Ntip(tree)
  stopifnot(n >= 10)
  colour <- c(unname(phyla[meta$Phylum]), rep(NA_character_, tree$Nnode))
  colour[is.na(colour)] <- "#999999"
  children <- split(tree$edge[, 2], factor(tree$edge[, 1], levels = seq_along(colour)))
  for (node in unique(tree$edge[, 1])) {
    child_colours <- unique(colour[children[[node]]])
    if (length(child_colours) == 1L) colour[node] <- child_colours
  }
  outer <- max(node.depth.edgelength(tree))
  limits <- c(-1.16, 1.16) * outer
  plot(tree, type = "fan", open.angle = 24, rotate.tree = 12, show.tip.label = FALSE,
       edge.color = colour[tree$edge[, 2]], edge.width = 0.42, x.lim = limits, y.lim = limits)
  xy <- get("last_plot.phylo", envir = .PlotPhyloEnv)
  angle <- atan2(xy$yy[seq_len(n)], xy$xx[seq_len(n)])
  for (i in seq_along(rings)) {
    tip <- which(meta[[names(rings)[i]]] > 0)
    radius <- outer * (1.055 + (i - 1) * 0.042)
    segments(radius * cos(angle[tip]), radius * sin(angle[tip]),
             (radius + 0.018 * outer) * cos(angle[tip]),
             (radius + 0.018 * outer) * sin(angle[tip]), col = rings[i], lwd = 0.35)
  }
  legend("bottom", c(names(phyla), "Circular plasmid", "Within-person HGT"),
         col = c(phyla, rings), lwd = 2.5, ncol = 2, bty = "n", cex = 0.66,
         inset = c(0, -0.07), xpd = NA)
  message("Plotted ", n, " annotated tree tips")
}

draw_cog <- function() {
  cog <- read_csv(file.path(data, "cog_enrichment.csv"), show_col_types = FALSE)
  cog <- subset(cog, scope == "all")
  zero <- cog$hgt_category_assignments == 0 & cog$non_scope_background_category_CDS > 0
  cog$log2_enrichment[zero] <- -5.35
  cog <- cog[order(cog$log2_enrichment, na.last = NA), ]
  fold <- cog$log2_enrichment
  y <- barplot(fold, horiz = TRUE, xlim = c(-5.65, 3.65), axes = FALSE,
               col = ifelse(fold >= 0, "#3B8F87", "#B14D67"), border = NA)
  text(-5.65, y, paste(cog$COG24_CATEGORY, cog$COG_category_label),
       pos = 2, offset = 0.35, xpd = NA, cex = 0.63)
  zero <- cog$hgt_category_assignments == 0
  text(-5.2, y[zero], "0 HGT CDS", pos = 4, col = "white", cex = 0.61)
  axis(1, at = c(-5, -3, -1, 0:3),
       labels = c("32×", "8×", "2×", "1×", "2×", "4×", "8×"), cex.axis = 0.74)
  abline(v = 0, col = "#737373", lwd = 0.6)
  title("COG enrichment of HGT-linked CDS", xlab = "← Genome background     Fold enrichment     HGT →",
        cex.main = 0.9, cex.lab = 0.79)
}

draw_network <- function() {
  nodes <- read_csv(file.path(data, "nodes.csv"),
                    col_types = cols(secondary_cluster = col_character()), show_col_types = FALSE)
  edges <- read_csv(file.path(data, "union_edges.csv"),
                    col_types = cols(species_1 = col_character(), species_2 = col_character()),
                    show_col_types = FALSE)
  edges <- subset(edges, phylum_1 == phylum_2)
  weak <- edges$n_cohorts_detected == 1
  from <- match(edges$species_1, nodes$secondary_cluster)
  to <- match(edges$species_2, nodes$secondary_cluster)
  stopifnot(nrow(edges) == 314, sum(weak) == 180, !anyNA(from), !anyNA(to))
  nodes$x <- nodes$x - mean(range(nodes$x))
  nodes$y <- nodes$y - mean(range(nodes$y))
  plot.new()
  plot.window(xlim = c(-6.1, 6.1), ylim = c(-5.45, 5.8), asp = 1)
  segments(nodes$x[from], nodes$y[from], nodes$x[to], nodes$y[to],
           col = adjustcolor(unname(phyla[edges$phylum_1]), alpha.f = 0.38),
           lwd = 0.75, lty = ifelse(weak, 2, 1))
  connected <- nodes$union_degree > 0
  points(nodes$x, nodes$y, pch = 21, bg = unname(phyla[nodes$Phylum]),
         col = ifelse(connected, "#202629", NA), lwd = 0.45,
         cex = 0.45 + 0.08 * sqrt(nodes$union_degree))
  loc <- rbind(Bacteroidota = c(-5.7, 1.7), Bacillota = c(-0.8, 5.2),
               Actinomycetota = c(3, 1.65), Pseudomonadota = c(1.7, -4.1))
  hubs <- subset(nodes, label_hub & Phylum %in% rownames(loc))
  x <- loc[hubs$Phylum, 1]
  y <- loc[hubs$Phylum, 2]
  segments(hubs$x, hubs$y, x, y, col = "#666666", lwd = 0.55)
  text(x, y, hubs$representative_Jay_Species, pos = 4, font = 3, cex = 0.65)
  legend("bottomright", sprintf(c("1 cohort (n=%d)", "≥2 cohorts (n=%d)"), c(sum(weak), sum(!weak))),
         lty = c(2, 1), col = "grey50", bty = "n", cex = 0.68)
}

cairo_pdf(file.path(out, "figure02.pdf"), width = 11.69, height = 8.27)
layout(matrix(c(1, 2, 1, 3), nrow = 2, byrow = TRUE), widths = c(1, 1.12))
par(mar = c(3, 0, 1.8, 0), xpd = NA)
draw_tree()
mtext("a", side = 3, adj = 0.02, line = 0.3, font = 2)
par(mar = c(3.2, 15, 2, 1), xpd = FALSE)
draw_cog()
mtext("b", side = 3, adj = 0, line = 0.3, font = 2)
par(mar = c(0.5, 0.5, 1.8, 0.6), xpd = NA)
draw_network()
mtext("c", side = 3, adj = 0.02, line = 0.3, font = 2)
invisible(dev.off())

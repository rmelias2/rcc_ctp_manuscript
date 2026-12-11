#' ---
#' title: Figure S1 — assembled panel
#' author: Roy Elias
#' date: 2026-11-12
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' A gene-wise permutation scatter plots; B NMF factor correlation heatmaps (observed, permuted);
#' C factor graph by dataset (top) and consensus communities (bottom) with factor-pair insets; D factors per community;
#' E marker gene heatmap. Panels are built in figS1A_genewise_permutation.R,
#' figS1B_NMF_consensus_heatmaps.R, figS1CD_infomap_graph_and_counts.R and figS1E_marker_genes_heatmap.R.

library(here)
library(tidyverse)
library(ggraph)

here::i_am("code/figS1.R")
output.path <- here("output/figS1")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
pA  <- readRDS(here("output/figS1/figS1A_genewise_permutation/FigS1A_panel.rds"))
pB  <- readRDS(here("output/figS1/figS1B_NMF_consensus_heatmaps/FigS1B_panels.rds"))
pCD <- readRDS(here("output/figS1/figS1CD_infomap_graph_and_counts/FigS1CD_panels.rds"))
pE  <- readRDS(here("output/figS1/figS1E_marker_genes_heatmap/FigS1E_panel.rds"))

leg <- theme(legend.text = element_text(size = 8), legend.title = element_text(size = 8), legend.key.size = unit(3, "mm"),
             legend.spacing.y = unit(1, "mm"), legend.margin = margin(0, 0, 0, 0))
gD  <- pCD$D + theme_bw(base_size = 8) + leg +
  theme(axis.text = element_text(size = 8, color = "black"), axis.text.x = element_text(angle = 45, hjust = 1))


# Draw ####
fig.w <- 7.5
h <- c(A = 2.1, B = 1.95, C = 4.8, D = 1.75); gap <- 0.2
top <- cumsum(c(0, head(h, -1) + gap)) + gap; names(top) <- names(h)
fig.h <- sum(h) + gap * (length(h) + 0.5)

panel_label <- function(k, top, left = 0) {
  grid::grid.text(k, x = unit(left, "in") + unit(1, "mm"), y = unit(1, "npc") - unit(top - gap, "in"), just = c("left", "top"),
                  gp = grid::gpar(fontsize = 10, fontface = "bold"))
}
draw <- function(g, top, h, left, w) {
  grid::pushViewport(grid::viewport(x = unit(left, "in"), y = unit(1, "npc") - unit(top, "in"), width = unit(w, "in"), height = unit(h, "in"),
                                    just = c("left", "top")))
  if (inherits(g, "ggplot")) print(g, newpage = FALSE) else grid::grid.draw(g)
  grid::popViewport()
}

cairo_pdf(here(output.path, "FigureS1.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid::grid.newpage()
draw(pA, top["A"], h["A"], 0.15, 7.2); panel_label("A", top["A"])
draw(pB$real, top["B"], h["B"], 0.15, 3.6); draw(pB$rand, top["B"], h["B"], 3.8, 3.6); panel_label("B", top["B"])
draw(pCD$C, top["C"], h["C"], 0.15, 3.75); panel_label("C", top["C"])
draw(pE, top["C"], h["C"], 3.95, 3.5); panel_label("E", top["C"], 3.85)
draw(gD, top["D"], h["D"], 0.15, 7.2); panel_label("D", top["D"])
dev.off()

sessionInfo()

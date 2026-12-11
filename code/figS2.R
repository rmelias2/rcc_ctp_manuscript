#' ---
#' title: Figure S2 — assembled panel
#' author: Roy Elias
#' date: 2026-11-12
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' A CTPscore distributions vs the gene-wise permuted null; B CTPscore and utilization heatmaps;
#' C utilized CTPs per sample. Panels are built in figS2_CTPscore_distributions_and_utilization.R.

library(here)
library(tidyverse)

here::i_am("code/figS2.R")
output.path <- here("output/figS2")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS2/figS2_CTPscore_distributions_and_utilization/FigS2_panels.rds"))


# Draw ####
fig.w <- 7.5; gap <- 0.2
h.A <- 2.7; h.B <- 3.4
fig.h <- h.A + h.B + 3 * gap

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

cairo_pdf(here(output.path, "FigureS2.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid::grid.newpage()
draw(p$A, gap, h.A, 0.15, 7.2); panel_label("A", gap)
draw(p$B, h.A + 2 * gap, h.B, 0.15, 4.9); panel_label("B", h.A + 2 * gap)
draw(p$C, h.A + 2 * gap + 0.4, 2.4, 5.1, 2.3); panel_label("C", h.A + 2 * gap, 5.05)
dev.off()

sessionInfo()

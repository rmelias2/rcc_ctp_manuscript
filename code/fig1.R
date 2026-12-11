#' ---
#' title: Figure 1 — assembled panel
#' author: Roy Elias
#' date: 2026-10-30
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: A CTP discovery schematic (placeholder for BioRender), B marker-gene
#' heatmap, shared legend, C R1 marker genes by dataset. Panels are built in
#' fig1B_CTPscore_expression_heatmap.R and fig1C_R1_recurrence_heatmap.R.

library(here)
library(tidyverse)
library(grid)

here::i_am("code/fig1.R")
output.path <- here("output/fig1")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
pB <- readRDS(here("output/fig1/fig1B_CTPscore_expression_heatmap/Fig1B_panel.rds"))
pC <- readRDS(here("output/fig1/fig1C_R1_recurrence_heatmap/Fig1C_panel.rds"))
pL <- readRDS(here("output/fig1/fig1C_R1_recurrence_heatmap/Fig1BC_legend.rds"))


# Draw ####
fig.w <- 19 / 2.54
w.A <- 0.235
h.AB <- 17.8; h.L <- 1.2; h.C <- 4.8
fig.h <- (h.AB + h.L + h.C + 0.5) / 2.54

panel_label <- function(k, top, left = 0) {
  grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  pushViewport(viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                        width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

cairo_pdf(here(output.path, "Figure1.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid.newpage()
place(0.1, h.AB, 0, w.A)
grid.rect(gp = gpar(col = "gray50", lty = "dashed", fill = NA))
grid.text("Schematic (placeholder)", gp = gpar(fontsize = 8, col = "gray40"))
popViewport()
place(0.1, h.AB, w.A, 1 - w.A); grid.draw(pB); popViewport()
place(h.AB + 0.2, h.L, 0, 1);   grid.draw(pL); popViewport()
place(h.AB + h.L + 0.4, h.C, 0, 1); grid.draw(pC); popViewport()

panel_label("A", 0.1)
panel_label("B", 0.1, w.A)
panel_label("C", h.AB + h.L + 0.4)
dev.off()

sessionInfo()

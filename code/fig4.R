#' ---
#' title: Figure 4 — assembled panel
#' author: Roy Elias
#' date: 2026-10-22
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: A pseudotime heatmap; B co-utilization with CTP relationship schematic (placeholder) and
#' C alteration table; D TME table and E schematic (placeholder). Panels are built in fig4_trajectory.R
#' (Fig4A_panel.rds, the stage / trajectory projection, is drawn in Figure S8D) and B in
#' figS8_trajectory_panels.R.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)

here::i_am("code/fig4.R")
output.path <- here("output/fig4")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
pB <- readRDS(here("output/fig4/fig4_trajectory/Fig4B_panel.rds"))
pC <- readRDS(here("output/fig4/fig4_trajectory/Fig4C_panel.rds"))
pD <- readRDS(here("output/fig4/fig4_trajectory/Fig4D_panel.rds"))
pCo <- readRDS(here("output/figS8/figS8_trajectory_panels/FigS8_panels.rds"))$D


# Draw ####
fig.w <- 19 / 2.54
h.A <- 12.7; h.BC <- 5.9; h.DE <- 5.3
fig.h <- (h.A + h.BC + h.DE + 0.6) / 2.54
w.co <- 0.25; w.sch <- 0.22; w.D <- 0.53

panel_label <- function(k, top, left = 0) {
  grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  pushViewport(viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                        width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}
placeholder <- function(txt) {
  grid.rect(gp = gpar(col = "gray50", lty = "dashed", fill = NA))
  grid.text(txt, gp = gpar(fontsize = 8, col = "gray40"))
  popViewport()
}

cairo_pdf(here(output.path, "Figure4.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid.newpage()
place(0.2, h.A, 0, 1);                      grid.draw(pC);              popViewport()
place(h.A + 0.4, h.BC, 0, w.co);            print(pCo, newpage = FALSE); popViewport()
place(h.A + 1.0, h.BC - 1.2, w.co, w.sch);  placeholder("CTP relationship\nschematic (placeholder)")
place(h.A + 0.4, h.BC, w.co + w.sch, 1 - w.co - w.sch); print(pB, newpage = FALSE); popViewport()
place(h.A + h.BC + 0.4, h.DE, 0, w.D);      print(pD, newpage = FALSE); popViewport()
place(h.A + h.BC + 0.6, h.DE - 0.4, w.D, 1 - w.D); placeholder("Schematic (placeholder)")

panel_label("A", 0.1)
panel_label("B", h.A + 0.4)
panel_label("C", h.A + 0.4, w.co + w.sch)
panel_label("D", h.A + h.BC + 0.4)
panel_label("E", h.A + h.BC + 0.4, w.D)
dev.off()

sessionInfo()

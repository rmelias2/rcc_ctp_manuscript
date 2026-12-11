#' ---
#' title: Figure S8 — assembled panel
#' author: Roy Elias
#' date: 2026-10-22
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: A per-CTP projection; B pseudotime, C dataset, D transcriptomic stage / trajectory projection
#' (fig4_trajectory.R), E grade. Panels are built in figS8_trajectory_panels.R; its co-utilization panel
#' is Figure 4B and its TME boxplots (F) are not drawn.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)

here::i_am("code/figS8.R")
output.path <- here("output/figS8")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS8/figS8_trajectory_panels/FigS8_panels.rds"))
p$D <- readRDS(here("output/fig4/fig4_trajectory/Fig4A_panel.rds"))


# Draw ####
fig.w <- 19 / 2.54
h.A <- 4.8; h.2 <- 6.4
fig.h <- (h.A + h.2 + 0.4) / 2.54
x2 <- c(0, 0.19, 0.38, 0.73, 1)

panel_label <- function(k, top, left = 0) {
  grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  pushViewport(viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                        width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

cairo_pdf(here(output.path, "FigureS8.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid.newpage()
place(0, h.A, 0, 1); print(p$A, newpage = FALSE); popViewport()
row2 <- list(p$B, p$C, p$D, p$E)
for (i in 1:4) {
  place(h.A + 0.2, h.2, x2[i], x2[i + 1] - x2[i]); print(row2[[i]], newpage = FALSE); popViewport()
}

panel_label("A", 0.1)
for (i in 1:4) panel_label(LETTERS[i + 1], h.A + 0.2, x2[i])
dev.off()

sessionInfo()

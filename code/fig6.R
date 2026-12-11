#' ---
#' title: Figure 6 — assembled panel
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Left: A TCGA stage I-III PFI and B IMmotion010 DFS KM curves by TS. Right: recurrence forests,
#' C TCGA and D IMmotion010. Panels are built in fig6_prognostic.R.

library(here)
library(tidyverse)
library(patchwork)
library(ggsurvfit)

here::i_am("code/fig6.R")
output.path <- here("output/fig6")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/fig6/fig6_prognostic/Fig6_panels.rds"))


# Draw ####
fig.w <- 19 / 2.54
h.km <- 6.4; h.f <- 5.2
fig.h <- (2 * h.km + 0.75) / 2.54

panel_label <- function(k, top, left = 0) {
  grid::grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
                  gp = grid::gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  grid::pushViewport(grid::viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                                    width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

cairo_pdf(here(output.path, "Figure6.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid::grid.newpage()
for (i in 1:2) {
  top <- 0.3 + (i - 1) * (h.km + 0.15)
  place(top, h.km, 0, 0.47); print(p[[LETTERS[i]]], newpage = FALSE); grid::popViewport()
  place(top + 0.4, h.f, 0.47, 0.53); print(p$C[[i]], newpage = FALSE); grid::popViewport()
  panel_label(LETTERS[i], top - 0.3)
}
panel_label("C", 0, 0.47); panel_label("D", h.km + 0.15, 0.47)
dev.off()

sessionInfo()

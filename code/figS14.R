#' ---
#' title: Figure S14 — assembled panel
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Row 1: A-B TS and trajectory by BAP1/PBRM1 class. Row 2: C-D TCGA OS KM curves by TS within
#' PBRM1-mutant and BAP1/PBRM1 wild-type tumors. Panels are built in figS14_genomic_subtypes.R.

library(here)
library(tidyverse)
library(patchwork)
library(ggsurvfit)

here::i_am("code/figS14.R")
output.path <- here("output/figS14")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS14/figS14_genomic_subtypes/FigS14_panels.rds"))


# Draw ####
fig.w <- 19 / 2.54
h.1 <- 6; h.km <- 8
fig.h <- (h.1 + h.km + 0.6) / 2.54

panel_label <- function(k, top, left = 0) {
  grid::grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
                  gp = grid::gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  grid::pushViewport(grid::viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                                    width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

cairo_pdf(here(output.path, "FigureS14.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid::grid.newpage()
for (i in 1:2) {
  place(0.3, h.1 - 0.3, (i - 1) / 2, 0.5); print(p[[LETTERS[i]]], newpage = FALSE); grid::popViewport()
  place(h.1 + 0.3, h.km, (i - 1) / 2, 0.5); print(p[[LETTERS[i + 2]]], newpage = FALSE); grid::popViewport()
  panel_label(LETTERS[i], 0, (i - 1) / 2); panel_label(LETTERS[i + 2], h.1, (i - 1) / 2)
}
dev.off()

sessionInfo()

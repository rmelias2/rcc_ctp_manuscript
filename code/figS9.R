#' ---
#' title: Figure S9 — assembled panel
#' author: Roy Elias
#' date: 2026-10-27
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One row: A R1 / B-RenEpi marker heatmap, B R1 / B-RenEpi violins.
#' Panels are built in figS9_R1_BRenEpi_RCCvsNormal.R.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)
library(ggrastr)

here::i_am("code/figS9.R")
output.path <- here("output/figS9")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS9/figS9_R1_BRenEpi_RCCvsNormal/FigS9_panels.rds"))


# Draw ####
fig.w <- 19 / 2.54
h.1 <- 6.5
fig.h <- (h.1 + 0.2) / 2.54
w.A <- 0.64

panel_label <- function(k, top, left = 0) {
  grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  pushViewport(viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                        width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

cairo_pdf(here(output.path, "FigureS9.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid.newpage()
place(0.1, h.1, 0, w.A);       grid.draw(p$A); popViewport()
place(0.1, h.1, w.A, 1 - w.A); print(p$B, newpage = FALSE); popViewport()

panel_label("A", 0.1)
panel_label("B", 0.1, w.A)
dev.off()

sessionInfo()

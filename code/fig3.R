#' ---
#' title: Figure 3 — assembled panel
#' author: Roy Elias
#' date: 2026-10-20
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page, three rows: A mutation dotplot, B boxplots + ROC curves,
#' C BAP1/PBRM1 heatmap. Panels are built in fig3_mutation_panel.R.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)

here::i_am("code/fig3.R")
output.path <- here("output/fig3")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
pA <- readRDS(here("output/fig3/fig3_mutation_panel/Fig3A_panel.rds"))
pB <- readRDS(here("output/fig3/fig3_mutation_panel/Fig3B_panels.rds"))
pC <- readRDS(here("output/fig3/fig3_mutation_panel/Fig3C_panel.rds"))

panelB <- wrap_plots(pB, nrow = 1) +
  plot_layout(guides = "collect") &
  theme(legend.position = "right")


# Draw ####
fig.w <- 19 / 2.54
h.A <- 7.6; h.B <- 4.4; h.C <- 8.4
fig.h <- (h.A + h.B + h.C + 0.6) / 2.54

panel_label <- function(k, top) {
  grid.text(k, x = unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
            gp = gpar(fontsize = 10, fontface = "bold"))
}

cairo_pdf(here(output.path, "Figure3.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid.newpage()
pushViewport(viewport(x = unit(4, "mm"), y = unit(1, "npc"), width = unit(1, "npc") - unit(4, "mm"),
                      height = unit(h.A, "cm"), just = c("left", "top")))
print(pA, newpage = FALSE)
popViewport()

pushViewport(viewport(x = unit(4, "mm"), y = unit(1, "npc") - unit(h.A + 0.2, "cm"),
                      width = unit(1, "npc") - unit(4, "mm"), height = unit(h.B, "cm"), just = c("left", "top")))
print(panelB, newpage = FALSE)
popViewport()

pushViewport(viewport(x = unit(4, "mm"), y = unit(1, "npc") - unit(h.A + h.B + 0.4, "cm"),
                      width = unit(1, "npc") - unit(4, "mm"), height = unit(h.C, "cm"), just = c("left", "top")))
grid.draw(pC)
popViewport()

panel_label("A", 0.1)
panel_label("B", h.A + 0.2)
panel_label("C", h.A + h.B + 0.4)
dev.off()

sessionInfo()

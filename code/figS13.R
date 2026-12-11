#' ---
#' title: Figure S13 — assembled panel
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: A-C oncoprints (shared legend) beside D-H, then I and J.
#' Panels are built in figS13_tracerx.R.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(patchwork)

here::i_am("code/figS13.R")
output.path <- here("output/figS13")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS13/figS13_tracerx/figS13_panels.rds"))


# Draw ####
hm <- function(h) wrap_elements(full = grid.grabExpr(draw(h, show_annotation_legend = FALSE, padding = unit(c(1, 5, 3, 1), "mm"))))
leg <- wrap_elements(full = grid.grabExpr(draw(p$legend)))
right <- wrap_plots(leg, p$D, p$E | p$F, p$G | p$H, ncol = 1, heights = c(2.0, 1.15, 1.6, 1.6))
mid <- (wrap_plots(hm(p$A), hm(p$B), hm(p$C), ncol = 1, heights = c(1.9, 1.9, 2.2)) | right) + plot_layout(widths = c(5.25, 2.25))
fig <- wrap_plots(mid, (wrap_elements(full = p$I) | wrap_elements(full = p$J)) + plot_layout(widths = c(3.9, 3.6)), ncol = 1, heights = c(6.65, 1.9)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "", "D", "E", "F", "G", "H", "I", "J"))) &
  theme(plot.tag = element_text(family = "Arial", size = 10, face = "bold"))
ggsave(here(output.path, "FigureS13.pdf"), fig, width = 7.5, height = 8.55, device = cairo_pdf, family = "Arial")

sessionInfo()

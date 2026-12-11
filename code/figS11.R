#' ---
#' title: Figure S11 — assembled panel
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: A spatial grid (shared legend), B trajectory per case, C TS by region,
#' D utilization scatter matrix. Panels are built in figS11S12_salgia_tumor_grid.R.

library(here)
library(tidyverse)
library(patchwork)
library(scales)

here::i_am("code/figS11.R")
output.path <- here("output/figS11")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS11/figS11S12_salgia_tumor_grid/FigS11_panels.rds"))
case_lab <- function(img) sub("case", "Case ", img)


# Draw ####
fig <- wrap_plots(
  (wrap_elements(full = p$A) | wrap_elements(full = p$A.leg)) + plot_layout(widths = c(6.2, 1.3)),
  (p$B | p$C | plot_spacer()) + plot_layout(widths = c(2.3, 3.9, 1.3)),
  (wrap_elements(full = p$D) | plot_spacer()) + plot_layout(widths = c(5.5, 2.0)), ncol = 1, heights = c(3.4, 2.3, 4.2)) +
  plot_annotation(tag_levels = list(c("A", "", "B", "C", "D"))) &
  theme(plot.tag = element_text(family = "Arial", size = 10, face = "bold"))
ggsave(here(output.path, "FigureS11.pdf"), fig, width = 7.5, height = 10.1, device = cairo_pdf)

sessionInfo()

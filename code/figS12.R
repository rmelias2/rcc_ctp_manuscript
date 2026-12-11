#' ---
#' title: Figure S12 — assembled panel
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: per-case H&E / Region / CTPscore grid with shared legend.
#' Panels are built in figS11S12_salgia_tumor_grid.R.

library(here)
library(tidyverse)
library(patchwork)

here::i_am("code/figS12.R")
output.path <- here("output/figS12")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS11/figS11S12_salgia_tumor_grid/FigS12_panels.rds"))


# Draw ####
fig <- (wrap_elements(full = p$grid) | wrap_elements(full = p$leg)) + plot_layout(widths = c(6.4, 1.1))
ggsave(here(output.path, "FigureS12.pdf"), fig, width = 7.5, height = 6.2, device = cairo_pdf)

sessionInfo()

#' ---
#' title: Figure 5 — assembled panel
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' A/B (Visium TS by region, R2 vs R4) beside C (spatial cases), D (TRACERx trees),
#' E/F (IMmotion010 paired Sankeys). Panels are built in fig5_AB_salgia.R,
#' fig5_D_tracerx_trees.R and fig5_EF_imm010.R.

library(here)
library(tidyverse)
library(patchwork)
library(ggalluvial)
library(scales)

here::i_am("code/fig5.R")
output.path <- here("output/fig5")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
abc <- readRDS(here("output/fig5/fig5_AB_salgia/Fig5ABC_panels.rds"))
pD  <- readRDS(here("output/fig5/fig5_D_tracerx_trees/Fig5D_panel.rds"))
ef  <- readRDS(here("output/fig5/fig5_EF_imm010/Fig5EF_panels.rds"))


# Draw ####
top <- ((abc$A / abc$B) | wrap_elements(full = abc$C) | wrap_elements(full = abc$C.leg)) + plot_layout(widths = c(1.55, 3.0, 0.75))
fig <- top / wrap_elements(full = pD) / (ef$E | ef$F) + plot_layout(heights = c(3.6, 3.7, 2.1)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "", "D", "E", "F"))) &
  theme(plot.tag = element_text(family = "Arial", size = 10, face = "bold"))
ggsave(here(output.path, "Figure5.pdf"), fig, width = 7.2, height = 9.6, device = cairo_pdf, family = "Arial")

sessionInfo()

#' ---
#' title: Figure S7 — assembled panel
#' author: Roy Elias
#' date: 2026-10-26
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One page: A CTPscore + utilization heatmap, B CTPmax distribution, in the
#' R1-R4 OFF cohort. Panels are built in figS7_R1R4_offcohort_CTPmax.R.

library(here)
library(tidyverse)
library(patchwork)

here::i_am("code/figS7.R")
output.path <- here("output/figS7")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
gA <- readRDS(here("output/figS7/figS7_R1R4_offcohort_CTPmax/FigS7A_panel.rds"))
gB <- readRDS(here("output/figS7/figS7_R1R4_offcohort_CTPmax/FigS7B_panel.rds"))


# Draw ####
gS8 <- wrap_elements(full = gA) / gB +
  plot_layout(heights = c(3.6, 2.2)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(family = "Arial", size = 10, face = "bold"))

ggsave(here(output.path, "FigureS7.pdf"), gS8, width = 7.2, height = 6.2,
       device = cairo_pdf, family = "Arial")

sessionInfo()

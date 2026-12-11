#' ---
#' title: Figure S5 — CTPs across normal / tumor / tumorgraft
#' author: Roy Elias
#' date: 2026-10-19
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' A: all 17 CTPs in normal kidney, tumors and tumorgrafts, Fisher's exact test on utilization.


library(here)
library(tidyverse)
library(grid)

here::i_am("code/figS5_tumorgraft.R")
output.path <- here("output/figS5/figS5_tumorgraft")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
gA <- readRDS(here("output/fig2/fig2_PDX/FigS_tissue_all_CTPs_panel.rds"))


# Draw ####
cairo_pdf(here(output.path, "FigureS5.pdf"), width = 7, height = 4.8, family = "Arial")
grid.newpage()
pushViewport(viewport(y = unit(1, "npc"), height = unit(4.7, "in"), just = "top"))
print(gA + theme(legend.position = "bottom") + guides(color = guide_legend(override.aes = list(size = 2, alpha = 1))), newpage = FALSE)
popViewport()
dev.off()

sessionInfo()

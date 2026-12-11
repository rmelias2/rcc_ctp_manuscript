#' ---
#' title: Figure S15 — assembled panel
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' A: IM151/JR101 subgroup forest (figS15_arm_interaction.R). B-E: PFS by arm in TS Early by TME-Endo
#' utilization, IM151 (B, C) and JR101 (D, E) (fig7_tme_treatment.R).

library(here)
library(tidyverse)
library(patchwork)
library(ggsurvfit)

here::i_am("code/figS15.R")
output.path <- here("output/figS15")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS15/figS15_arm_interaction/FigS15_panels.rds"))
arm.cols <- c("#CB181D", "#2166AC")
early <- readRDS(here("output/fig7/fig7_tme_treatment/Fig7_panels.rds"))$B[c(1, 2, 5, 6)]


# Draw ####
fig.w <- 19 / 2.54
h.A <- 0.29 * p$A.rows + 1.4; h.km <- 5.7; off <- 1.35; top <- h.A + 0.8
fig.h <- (top + off + h.km + 0.25) / 2.54
c0 <- 0.022; cw <- 0.2425

panel_label <- function(k, top, left = 0) {
  grid::grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
                  gp = grid::gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  grid::pushViewport(grid::viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                                    width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

km_row <- function(cells, top, first, ts) {
  yk <- unit(1, "npc") - unit(top + 0.18, "cm")
  grid::grid.segments(unit(c(0.04, 0.165), "npc"), yk, unit(c(0.06, 0.185), "npc"), yk, gp = grid::gpar(col = arm.cols, lwd = 1.5))
  grid::grid.text(c("Sunitinib (S)", "IO + VEGF (IO)"), x = unit(c(0.064, 0.189), "npc"), y = yk, just = "left", gp = grid::gpar(fontsize = 8))
  grid::grid.text(paste("Transcriptomic stage", ts), x = unit(0.5, "npc"), y = yk, gp = grid::gpar(fontsize = 8, fontface = "bold"))
  ys <- unit(1, "npc") - unit(top + 0.8, "cm")
  grid::grid.segments(unit(c0 + c(0, 2) * cw + 0.01, "npc") + unit(2, "mm"), ys, unit(c0 + c(2, 4) * cw - 0.01, "npc") + unit(2, "mm"), ys, gp = grid::gpar(lwd = 0.6))
  grid::grid.text(c("IM151", "JR101"), x = unit(c0 + c(1, 3) * cw, "npc") + unit(2, "mm"), y = unit(1, "npc") - unit(top + 0.62, "cm"),
                  gp = grid::gpar(fontsize = 8, fontface = "bold"))
  grid::grid.text(rep(c("TME-Endo not utilized", "TME-Endo utilized"), 2), x = unit(c0 + (0:3 + 0.5) * cw, "npc") + unit(2, "mm"),
                  y = unit(1, "npc") - unit(top + 1.07, "cm"), gp = grid::gpar(fontsize = 8))
  for (i in 1:4) {
    place(top + off, h.km, c0 + (i - 1) * cw, cw); print(cells[[i]], newpage = FALSE); grid::popViewport()
    panel_label(LETTERS[first + i - 1], top + 0.95, c0 + (i - 1) * cw - 0.02)
  }
}

cairo_pdf(here(output.path, "FigureS15.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid::grid.newpage()
grid::pushViewport(grid::viewport(x = unit(4, "mm"), y = unit(1, "npc") - unit(0.4, "cm"), width = unit(1, "npc") - unit(6, "mm"),
                                  height = unit(h.A, "cm"), just = c("left", "top")))
print(p$A, newpage = FALSE); grid::popViewport(); panel_label("A", 0)
km_row(early, top, 2, "Early")
dev.off()

sessionInfo()

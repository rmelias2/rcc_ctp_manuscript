#' ---
#' title: Figure S10 — assembled panel
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Row 1: A grade, B AJCC stage (TCGA). Row 2: C sarcomatoid features (TCGA, IM151), D IMDC risk (IM151);
#' TS then trajectory in each. Row 3: E TCGA OS, F IM151 PFS, G JR101 PFS by TS. Panels are built in
#' figS10_clinicopathologic.R.

library(here)
library(tidyverse)
library(patchwork)
library(ggsurvfit)

here::i_am("code/figS10.R")
output.path <- here("output/figS10")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
p <- readRDS(here("output/figS10/figS10_clinicopathologic/FigS10_panels.rds"))
b <- p$bars
noy <- theme(axis.title.y = element_blank())
row1 <- (b$A$TS + (b$A$Trajectory + noy) + (b$B$TS + noy) + (b$B$Trajectory + noy) + plot_layout(guides = "collect", widths = c(3, 3, 4, 4))) &
  theme(legend.position = "bottom", legend.box.spacing = unit(0, "mm"), legend.margin = margin(0, 6, 0, 6))
row2 <- (b$C.TCGA$TS + (b$C.TCGA$Trajectory + noy) + (b$C.IM151$TS + noy) + (b$C.IM151$Trajectory + noy) + (b$D$TS + noy) + (b$D$Trajectory + noy) +
           plot_layout(widths = c(2, 2, 2, 2, 3, 3))) & theme(legend.position = "none")


# Draw ####
fig.w <- 19 / 2.54
h.1 <- 6; h.2 <- 5.6; h.km <- 7
fig.h <- (h.1 + h.2 + h.km + 1.2) / 2.54

panel_label <- function(k, top, left = 0) {
  grid::grid.text(k, x = unit(left, "npc") + unit(1, "mm"), y = unit(1, "npc") - unit(top, "cm"), just = c("left", "top"),
                  gp = grid::gpar(fontsize = 10, fontface = "bold"))
}
place <- function(top, h, left, w) {
  grid::pushViewport(grid::viewport(x = unit(left, "npc") + unit(4, "mm"), y = unit(1, "npc") - unit(top, "cm"),
                                    width = unit(w, "npc") - unit(4, "mm"), height = unit(h, "cm"), just = c("left", "top")))
}

cairo_pdf(here(output.path, "FigureS10.pdf"), width = fig.w, height = fig.h, family = "Arial")
grid::grid.newpage()
place(0.3, h.1 - 0.3, 0, 1); print(row1, newpage = FALSE); grid::popViewport()
panel_label("A", 0); panel_label("B", 0, 0.47)
t2 <- h.1 + 0.3
place(t2 + 0.3, h.2 - 0.3, 0, 1); print(row2, newpage = FALSE); grid::popViewport()
panel_label("C", t2); panel_label("D", t2, 0.62)
t3 <- t2 + h.2 + 0.3
for (i in 1:3) {
  place(t3 + 0.3, h.km, (i - 1) / 3, 1 / 3); print(p$kms[[i]], newpage = FALSE); grid::popViewport()
  panel_label(LETTERS[i + 4], t3, (i - 1) / 3)
}
dev.off()

sessionInfo()

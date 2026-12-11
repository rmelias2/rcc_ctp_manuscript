#' ---
#' title: Figure S3 — Binarized scRNA-seq UMAP grid (FDR-significant CTP cells)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' A: cell type + 17 CTP UMAPs in 6 rows × 3 blocks of Li / Zhang / Alchahin.
#' Cells utilizing the CTP (from 3.03) are colored red; all others are
#' grey. B: stacked bar built in figS3B_stackedbar.R.

library(here)
library(tidyverse)
library(patchwork)
library(ggrastr)
library(grid)

here::i_am("code/figS3_UMAPs_binned.R")
output.path <- here("output/figS3/figS3_UMAPs_binned")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
li.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"))
zhang.meta <- read_rds(here("output/3.03_score_ctps_scrna/Zhang/ctp.meta.rds"))
al.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Alchahin/ctp.meta.rds"))


# Orderings ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "TME-Stroma", "TME-Endo", "TME-Myelo", "TME-Tcell",
               "B-RenEpi", "B-Epi",
               "MP-Prolif", "MP-Cilia", "MP-Unch", "MP-Trans", "MP-Ychr")
cell.cols <- c("RCC" = "#6A3D9A", "B-Epi" = "#E69F00",
               "Myeloid/APC" = "#009E73", "T/NK" = "#F0E442",
               "B-cell" = "cyan", "Stromal" = "blue3", "Endothelial" = "red3")


# Datasets (per-cell CTP utilization from 3.03) ####
datasets <- list(Li = li.meta, Zhang = zhang.meta, Alchahin = al.meta) %>%
  map(~ .x %>%
        filter(!is.na(consolidated_celltype), consolidated_celltype != "Unk"))


# Figure S3 — compact grid (A, 6 rows x 3 blocks of Li / Zhang / Alchahin) + stacked bars (B) ####
ctp_present <- intersect(ctp.order, names(datasets[[1]]))
s3.items <- c("Cell type", ctp_present)
ds.names <- names(datasets)

s3_theme <- theme_void(base_size = 8) +
  theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.3),
        plot.title   = element_text(hjust = 0.5, size = 8, face = "bold", margin = margin(b = 1)),
        plot.margin  = unit(rep(0.4, 4), "mm"),
        aspect.ratio = 1)

s3_panel <- function(df, item, title = NULL) {
  if (item == "Cell type") {
    p <- ggplot(df, aes(umap1, umap2, color = consolidated_celltype)) +
      geom_point_rast(size = 0.02, alpha = 0.9, shape = 16, stroke = 0) +
      scale_color_manual(values = cell.cols, name = "Cell type", drop = FALSE,
                         labels = c("B-Epi" = "Benign-Epi"),
                         guide = guide_legend(override.aes = list(size = 2)))
  } else {
    sig <- df[[paste0(item, "_util")]]
    d <- tibble(umap1 = df$umap1, umap2 = df$umap2,
                util = factor(if_else(sig, "Significant", "Not significant"),
                              levels = c("Significant", "Not significant"))) %>%
      arrange(desc(util))
    p <- ggplot(d, aes(umap1, umap2, color = util)) +
      geom_point_rast(size = 0.02, alpha = 0.8, shape = 16, stroke = 0) +
      scale_color_manual(values = c("Significant" = "#CB181D", "Not significant" = "grey85"),
                         name = "CTP utilization", drop = FALSE,
                         guide = guide_legend(override.aes = list(size = 2)))
  }
  p + s3_theme + ggtitle(title)
}

s3_label <- function(label) {
  ggplot() + annotate("text", x = 0.5, y = 0.5, label = label, angle = 90, size = 8 / .pt, fontface = "bold") +
    theme_void()
}

s3.plots <- list()
for (r in 0:5) {
  for (b in 1:3) {
    item <- s3.items[3 * r + b]
    s3.plots <- c(s3.plots, list(s3_label(item)),
                  map(ds.names, ~ s3_panel(datasets[[.x]], item, title = if (r == 0) .x else NULL)))
  }
}
panelA <- wrap_plots(s3.plots, ncol = 12, widths = rep(c(0.12, 1, 1, 1), 3)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom", legend.box = "horizontal",
        legend.title = element_text(size = 8, face = "bold"), legend.text = element_text(size = 8),
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))

panelB <- readRDS(here("output/figS3/figS3B_stackedbar/FigS3B_panel.rds"))

cairo_pdf(here(output.path, "FigureS3.pdf"), width = 7, height = 9.4, family = "Arial")
grid.newpage()
pushViewport(viewport(y = unit(1, "npc"), height = unit(5.6, "in"), just = "top"))
print(panelA, newpage = FALSE)
popViewport()
pushViewport(viewport(y = unit(0, "npc"), height = unit(3.7, "in"), just = "bottom"))
print(panelB, newpage = FALSE)
popViewport()
grid.text("A", x = unit(1, "mm"), y = unit(1, "npc") - unit(1, "mm"), just = c("left", "top"),
          gp = gpar(fontsize = 10, fontface = "bold"))
grid.text("B", x = unit(1, "mm"), y = unit(3.7, "in"), just = c("left", "top"),
          gp = gpar(fontsize = 10, fontface = "bold"))
dev.off()

sessionInfo()

#' ---
#' title: Figure S1B — Consensus correlation heatmaps of NMF factors (real vs random)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Pairwise Pearson-correlation heatmaps over the gene-loading vectors of
#' all NMF factors (k = 10..25, three cohorts). Real-data factors form
#' multi-cohort blocks (`heatmap_real`); permuted-data factors do not
#' (`heatmap_rand`).

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/figS1B_NMF_consensus_heatmaps.R")
output.path <- here("output/figS1/figS1B_NMF_consensus_heatmaps")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
MP      <- readRDS(here("output/2.01_define_ctps_merge_nmf_factors/merged_A_matrices.rds"))
rand_MP <- readRDS(here("output/2.01_define_ctps_merge_nmf_factors/rand_merged_A_matrices.rds"))


# Plot helper ####
col_fun <- colorRamp2(c(-1, -0.2, 0, 0.2, 1),
                      c("blue", "white", "white", "white", "red"))

draw_corr_heatmap <- function(mp, out_pdf) {
  mat   <- cor(mp, method = "pearson")
  clust <- heatmap_cluster(mat)
  dataset <- str_extract(colnames(mat), "^[A-Za-z0-9]+(?=_k\\d+_P\\d+)")

  ds_cols <- c(IM151 = "red", TCGA = "darkgreen", JR101 = "blue")

  ha <- HeatmapAnnotation(" " =
    anno_simple(dataset, col = ds_cols, pt_size = unit(1, "mm")),
    height = unit(1.5, "mm"))
  ra <- rowAnnotation(" " =
    anno_simple(dataset, col = ds_cols, pt_size = unit(1, "mm")),
    width  = unit(1.5, "mm"))

  h <- Heatmap(mat,
               top_annotation = ha, left_annotation = ra,
               col = col_fun, show_column_names = FALSE,
               name = "Cor",
               cluster_rows    = clust$row_dend,
               cluster_columns = clust$col_dend,
               show_row_names  = FALSE, show_row_dend = FALSE,
               use_raster      = TRUE,  raster_quality = 10)

  ds_legend <- Legend(labels = c("IM151", "TCGA", "JR101"),
                      title = "Dataset",
                      legend_gp   = gpar(fill = ds_cols),
                      border      = "black",
                      grid_height = unit(2, "mm"),
                      grid_width  = unit(2, "mm"),
                      title_gp    = gpar(fontsize = 8),
                      labels_gp   = gpar(fontsize = 8),
                      ncol = 1)

  cairo_pdf(here(output.path, out_pdf), width = 2.5, height = 2, family = "Arial")
  draw(h, annotation_legend_list = list(ds_legend))
  dev.off()
  grid.grabExpr(draw(h, annotation_legend_list = list(ds_legend)), width = 3.6, height = 1.95)
}


# Real and permuted ####
g.real <- draw_corr_heatmap(MP,      "heatmap_real.pdf")
g.rand <- draw_corr_heatmap(rand_MP, "heatmap_rand.pdf")
saveRDS(list(real = g.real, rand = g.rand), here(output.path, "FigS1B_panels.rds"))

sessionInfo()

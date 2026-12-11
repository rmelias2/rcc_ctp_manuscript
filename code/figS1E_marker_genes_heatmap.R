#' ---
#' title: Figure S1E — Top-100 marker-gene aggregate-weight heatmap per CTP
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Row-split heatmap of the top 100 marker genes per CTP (rows, in
#' canonical 17-CTP order) against all 17 CTP columns, colored by
#' aggregated NMF weight. Curated gene labels on the left match
#' `data/curated/fig1_genes_to_annotate.xlsx`.

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(readxl)

here::i_am("code/figS1E_marker_genes_heatmap.R")
output.path <- here("output/figS1/figS1E_marker_genes_heatmap")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
agg <- readRDS(here("output/2.03_define_ctps_marker_genes/ctp_aggweights.rds"))
agg.mat <- as.matrix(dplyr::select(agg, -gene))
rownames(agg.mat) <- agg$gene


# CTP order + gene order (top 100 per CTP in canonical order) ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Ychr", "MP-Cilia", "MP-Trans", "MP-Unch",
               "TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma",
               "B-RenEpi", "B-Epi")
ctp.order <- intersect(ctp.order, colnames(agg.mat))

top.list  <- character(0)
row.group <- character(0)
for (ctp in ctp.order) {
  ranked <- rownames(agg.mat)[order(agg.mat[, ctp], decreasing = TRUE)]
  cand   <- head(unique(ranked), 100)
  top.list  <- c(top.list,  cand)
  row.group <- c(row.group, rep(ctp, length(cand)))
}

mat <- agg.mat[top.list, ctp.order]


# Curated gene labels ####
genes_xlsx <- read_excel(here("data/curated/fig1_genes_to_annotate.xlsx"))
left_labels <- genes_xlsx %>% filter(!is.na(Annotate)) %>% pull(Annotate)
mark_at_left <- which(rownames(mat) %in% left_labels)
left_labels  <- rownames(mat)[mark_at_left]

dups    <- names(table(left_labels))[table(left_labels) > 1]
col_vec <- ifelse(left_labels %in% dups, "red", "black")

left_mark <- rowAnnotation(
  mark = anno_mark(at = mark_at_left, labels = left_labels,
                   which = "row", side = "left",
                   labels_gp = gpar(fontsize = 8, col = col_vec))
)


# Heatmap ####
row.split <- factor(row.group, levels = ctp.order)

h <- Heatmap(
  mat,
  name              = "Agg Weight",
  cluster_rows      = FALSE,
  cluster_columns   = FALSE,
  column_names_gp   = gpar(fontsize = 8),
  show_row_dend     = FALSE,
  show_column_dend  = FALSE,
  show_row_names    = FALSE,
  row_title         = NULL,
  border            = "black",
  row_split         = row.split,
  row_gap           = unit(0.5, "mm"),
  left_annotation   = left_mark,
  heatmap_legend_param = list(title = "Agg Weight")
)

cairo_pdf(here(output.path, "marker_genes_heatmap.pdf"), width = 3.5, height = 5, family = "Arial")
draw(h)
dev.off()
saveRDS(grid.grabExpr(draw(h), width = 3.5, height = 4.8), here(output.path, "FigS1E_panel.rds"))

sessionInfo()

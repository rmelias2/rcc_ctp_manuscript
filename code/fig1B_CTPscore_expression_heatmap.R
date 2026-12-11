#' ---
#' title: Figure 1B — Combined CTP marker-gene expression heatmap
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Three-cohort (TCGA / IMmotion151 / JAVELIN Renal 101) heatmap of
#' z-scaled expression for the top 100 marker genes per CTP, with samples
#' split by CTPmax and clustered within each split, and CTPscore z-scores
#' annotated above. Curated gene labels are read from
#' `data/curated/fig1_genes_to_annotate.xlsx`.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(readxl)
library(rC3TP)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/fig1B_CTPscore_expression_heatmap.R")
output.path <- here("output/fig1/fig1B_CTPscore_expression_heatmap")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL

zscore.ctp <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))


# CTP order and marker genes (top 100 per CTP from rC3TP::ctp_weights) ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Ychr", "MP-Cilia", "MP-Trans", "MP-Unch",
               "TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma",
               "B-RenEpi", "B-Epi")

genes_of_interest <- ctp_weights[ctp.order] %>%
  map(~ rownames(.x)[1:100])

df_genes <- data.frame(
  CTP  = rep(names(genes_of_interest), times = lengths(genes_of_interest)),
  gene = unlist(genes_of_interest, use.names = FALSE),
  row.names = NULL,
  stringsAsFactors = FALSE
)
df_genes$CTP <- factor(df_genes$CTP, levels = ctp.order)


# Restrict to tumor samples and z-scale per cohort ####
tumor.se <- se[, se$type == "Tumor"]
meta     <- as.data.frame(colData(tumor.se))

ctps <- rownames(zscore.ctp)
zscore.ctp.df <- as.data.frame(t(zscore.ctp))
zscore.ctp.df$sampleID <- colnames(zscore.ctp)

counts <- assays(tumor.se)[[1]]
subset <- counts[df_genes$gene, ]

tcga.subset <- subset[, tumor.se[, tumor.se$cohort == "TCGA"]$sampleID]
im.subset   <- subset[, tumor.se[, tumor.se$cohort == "IM151"]$sampleID]
jr.subset   <- subset[, tumor.se[, tumor.se$cohort == "JR101"]$sampleID]

mat1 <- t(scale(t(tcga.subset)))
mat2 <- t(scale(t(im.subset)))
mat3 <- t(scale(t(jr.subset)))

mat <- cbind(mat1, mat2, mat3)
mat <- mat[, colnames(counts)]


# Sample-level metadata: max CTP per sample ####
meta <- left_join(meta, zscore.ctp.df)
meta <- meta %>%
  rowwise() %>%
  mutate(
    max_ctp_value = max(c_across(all_of(ctps)), na.rm = TRUE),
    CTP_max_name  = ctps[which.max(c_across(all_of(ctps)))]
  ) %>%
  ungroup() %>%
  dplyr::select(-max_ctp_value)

meta$CTP_max_name <- factor(meta$CTP_max_name, levels = ctp.order)


# Top annotation: per-sample CTPscore z-scores + dataset ####
col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
hm.col  <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))

## ComplexHeatmap doesn't accept "-" in annotation names
top.anno.meta <- meta
colnames(top.anno.meta) <- str_replace(colnames(top.anno.meta), "-", "_")
top.anno.order <- str_replace(ctp.order, "-", "_")

anno_df <- top.anno.meta[, top.anno.order, drop = FALSE]

col_list <- setNames(rep(list(col_fun), length(top.anno.order)), top.anno.order)
anno_df$Dataset    <- meta$dataset
col_list$Dataset   <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")

ha <- HeatmapAnnotation(
  df                  = anno_df,
  col                 = col_list,
  na_col              = "white",
  show_legend         = FALSE,
  annotation_name_gp  = gpar(fontsize = 8),
  annotation_label    = c(ctp.order, "Dataset"),
  simple_anno_size    = unit(0.25, "cm")
)


# Standalone legends ####
ctp.legend <- Legend(
  col_fun       = col_fun,
  title         = "CTPscore",
  direction     = "horizontal",
  grid_width    = unit(2, "mm"),
  title_gp      = gpar(fontsize = 8),
  labels_gp     = gpar(fontsize = 8)
)
heatmap.legend <- Legend(
  col_fun       = hm.col,
  title         = "Norm. Exp.",
  direction     = "horizontal",
  grid_width    = unit(2, "mm"),
  title_gp      = gpar(fontsize = 8),
  labels_gp     = gpar(fontsize = 8)
)
dataset.legend <- Legend(
  labels        = c("IM151", "JR101", "TCGA"),
  title         = "Dataset",
  direction     = "horizontal",
  legend_gp     = gpar(fill = c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")),
  border        = "black",
  grid_height   = unit(2, "mm"),
  grid_width    = unit(2, "mm"),
  title_gp      = gpar(fontsize = 8),
  labels_gp     = gpar(fontsize = 8),
  ncol          = 1
)


# Curated left-side gene labels ####
genes <- read_excel(here("data/curated/fig1_genes_to_annotate.xlsx"))
left_genes_to_label <- genes %>% filter(!is.na(Annotate)) %>% pull(Annotate)
mark_at_left <- which(rownames(mat) %in% left_genes_to_label)
left_genes_to_label <- rownames(mat)[mark_at_left]

tab     <- table(left_genes_to_label)
dups    <- names(tab)[tab > 1]
col_vec <- ifelse(left_genes_to_label %in% dups, "red", "black")

left_mark <- rowAnnotation(
  mark = anno_mark(
    at        = mark_at_left,
    labels    = left_genes_to_label,
    which     = "row",
    side      = "left",
    labels_gp = gpar(fontsize = 8, col = col_vec)
  )
)


# Heatmap ####
clust <- heatmap_cluster(mat)

h <- Heatmap(
  mat,
  show_heatmap_legend = FALSE,
  top_annotation      = ha,
  col                 = hm.col,
  show_column_names   = FALSE,
  name                = "Normalized Expression",
  column_order        = clust$col_dend$order,
  show_row_names      = FALSE,
  show_row_dend       = FALSE,
  column_title_gp     = gpar(fontsize = 8),
  cluster_rows        = FALSE,
  left_annotation     = left_mark,
  row_title_side      = "right",
  row_title_gp        = gpar(fontsize = 8),
  row_title_rot       = 0,
  border              = "black",
  row_split           = df_genes$CTP,
  row_names_gp        = gpar(fontsize = 8),
  column_split        = meta$CTP_max_name,
  cluster_columns     = FALSE,
  column_title_rot    = 90,
  use_raster          = TRUE,
  raster_quality      = 10,
  raster_device       = "png",
  raster_by_magick    = TRUE
)

pB <- grid.grabExpr(draw(h), width = 14.1 / 2.54, height = 17.8 / 2.54)
saveRDS(pB, here(output.path, "Fig1B_panel.rds"))

cairo_pdf(here(output.path, "Fig1B_CTPscore_expression_heatmap.pdf"), width = 18.6 / 2.54, height = 17.6 / 2.54, family = "Arial")
draw(h,
     annotation_legend_list = list(ctp.legend, heatmap.legend, dataset.legend),
     annotation_legend_side = "right")
dev.off()

sessionInfo()

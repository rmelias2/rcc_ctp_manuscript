#' ---
#' title: Figure 2A — Over-Representation Analysis (Hallmark + C1 + GO:BP) of CTP marker genes
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Per-CTP hypergeometric ORA (`fgsea::fora`) against MSigDB v2025.1
#' Hallmark, C1 (positional), and C5 GO:BP collections. Pathways are
#' filtered to BH-adjusted p < 0.05; per CTP we retain the top-N most
#' significant pathways (3 for Hallmark, 2 for C1 / GO:BP — matching
#' the manuscript). The three resulting -log10(BH-adjusted p) heatmaps
#' are drawn side-by-side as Fig 2A (`Comb_ORA_Heatmap.pdf`).

library(here)
library(tidyverse)
library(fgsea)
library(ComplexHeatmap)
library(circlize)
library(matrixStats)
library(gtools)
library(rC3TP)

here::i_am("code/fig2A_ORA.R")
output.path <- here("output/fig2A_ORA")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Universe: every gene that received a non-zero aggregated NMF weight
# during CTP marker-gene aggregation (matches the universe used in the
# original 10.3_markerGSEA pipeline, where `all_genes = patternmarkers$gene`).
agg     <- readRDS(here("output/2.03_define_ctps_marker_genes/ctp_aggweights.rds"))
universe <- unique(agg$gene)


# CTP order + top-100 marker gene lists from rC3TP ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
               "B-Epi", "B-RenEpi",
               "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
ctp.order <- intersect(ctp.order, names(ctp_weights))

ctp_genes <- map(ctp_weights[ctp.order], rownames)


# MSigDB v2025.1 collections (frozen GMTs in data/gene_signatures/) ####
gmt_dir <- here("data/gene_signatures/msigdb_v2025.1.Hs_GMTs")
gene_sets <- list(
  HALLMARK      = gmtPathways(file.path(gmt_dir, "h.all.v2025.1.Hs.symbols.gmt")),
  C1_positional = gmtPathways(file.path(gmt_dir, "c1.all.v2025.1.Hs.symbols.gmt")),
  C5_GOBP       = gmtPathways(file.path(gmt_dir, "c5.go.bp.v2025.1.Hs.symbols.gmt"))
)


# Per-CTP × per-collection ORA ####
ora_results <- function(gene_list, pathways, label) {
  imap_dfr(gene_list, function(g, ctp) {
    fora(pathways = pathways, genes = g, universe = universe) %>%
      as_tibble() %>%
      mutate(comparison    = ctp,
             collection    = label,
             # `overlapGenes` is a list-column; flatten to "GENE1,GENE2,..."
             # so write_csv preserves the gene-set membership info.
             overlapGenes  = vapply(overlapGenes,
                                    function(x) paste(x, collapse = ","),
                                    character(1)))
  })
}

hall_res <- ora_results(ctp_genes, gene_sets$HALLMARK,      "HALLMARK")
c1_res   <- ora_results(ctp_genes, gene_sets$C1_positional, "C1_positional")
gobp_res <- ora_results(ctp_genes, gene_sets$C5_GOBP,       "C5_GOBP")

write_csv(hall_res, here(output.path, "ORA_HALLMARK_results.csv"))
write_csv(c1_res,   here(output.path, "ORA_C1_positional_results.csv"))
write_csv(gobp_res, here(output.path, "ORA_C5_GOBP_results.csv"))


# Heatmap helper — port of code/functions/gsea_multi_NES_heatmap.R (ORA branch) ####
make_ora_heatmap <- function(df,
                             top.only           = NA_integer_,
                             adj.pval.threshold = 0.05,
                             col.order          = ctp.order,
                             type_label         = "ORA") {
  scores <- df %>% mutate(log10adjp = -log10(padj))

  if (!is.na(adj.pval.threshold)) {
    scores <- filter(scores, padj < adj.pval.threshold)
  }
  if (!is.na(top.only)) {
    scores <- scores %>%
      group_by(comparison) %>%
      arrange(padj) %>%
      slice_head(n = top.only) %>%
      ungroup()
  }

  wide <- scores %>%
    dplyr::select(pathway, log10adjp, comparison) %>%
    pivot_wider(names_from = comparison, values_from = log10adjp,
                values_fill = 0)
  mat <- as.matrix(dplyr::select(wide, -pathway))
  rownames(mat) <- wide$pathway

  # Reinject missing CTP columns
  missing <- setdiff(col.order, colnames(mat))
  if (length(missing)) {
    zblk <- matrix(0, nrow = nrow(mat), ncol = length(missing),
                   dimnames = list(rownames(mat), missing))
    mat <- cbind(mat, zblk)
  }
  mat <- mat[, intersect(col.order, colnames(mat)), drop = FALSE]

  # Strip MSigDB collection prefixes
  rownames(mat) <- sub("^HALLMARK_", "", rownames(mat))
  rownames(mat) <- sub("^GOBP_",     "", rownames(mat))

  # Drop pathways below threshold (defensive — should be filtered above)
  thresh <- -log10(adj.pval.threshold)
  keep   <- rowMaxs(mat) > thresh
  mat    <- mat[keep, , drop = FALSE]

  mat <- t(mat)  # rows = CTPs, columns = pathways

  col_fun <- colorRamp2(c(0, 1.2, 1.3, 10),
                        c("blue", "blue", "purple3", "yellow"))

  Heatmap(
    mat,
    rect_gp             = gpar(col = "black", lwd = 2),
    col                 = col_fun,
    column_title        = type_label,
    cluster_columns     = TRUE,
    cluster_rows        = FALSE,
    row_names_side      = "left",
    row_names_gp        = gpar(fontsize = 6, fontface = "bold"),
    column_names_gp     = gpar(fontsize = 6, fontface = "bold"),
    column_names_rot    = 45,
    heatmap_legend_param = list(
      title       = "log10(AdjP)",
      title_gp    = gpar(fontsize = 6, fontface = "bold"),
      grid_height = unit(2, "mm"),
      grid_width  = unit(2, "mm"),
      labels_gp   = gpar(fontsize = 6))
  )
}


# Build three heatmaps with the same top-N counts as the original ####
h1 <- make_ora_heatmap(hall_res, top.only = 3, type_label = "Hallmark")
h2 <- make_ora_heatmap(gobp_res, top.only = 2, type_label = "GO:BP")
h3 <- make_ora_heatmap(c1_res,   top.only = 2, type_label = "C1 (positional)")


# Per-collection heatmaps + combined panel ####
pdf(here(output.path, "ORA_Hallmark_Heatmap.pdf"), width = 8, height = 5); draw(h1); dev.off()
pdf(here(output.path, "ORA_GOBP_Heatmap.pdf"),     width = 8, height = 5); draw(h2); dev.off()
pdf(here(output.path, "ORA_C1_Heatmap.pdf"),       width = 8, height = 5); draw(h3); dev.off()

pdf(here(output.path, "Comb_ORA_Heatmap.pdf"), width = 5.2, height = 4.4)
draw(h1 + h2 + h3)
dev.off()

sessionInfo()

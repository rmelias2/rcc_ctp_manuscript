#' ---
#' title: Figure 2A — Over-Representation Analysis (GO:BP) of CTP marker genes
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Per-CTP hypergeometric ORA against GO:BP (`clusterProfiler::enrichGO`,
#' gene sets of 10-500 genes), redundant terms removed with
#' `clusterProfiler::simplify` (Wang similarity, cutoff 0.7). Terms are
#' filtered to BH-adjusted p < 0.05; the top 2 non-redundant terms of each
#' CTP are shown, ordered stepwise by CTP, as Fig 2A. A separate panel
#' (Fig 2F) shows the Pearson correlation of CTP scores with GSVA scores of
#' published RCC signatures (3.10).

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(matrixStats)
library(rC3TP)
library(clusterProfiler)
library(org.Hs.eg.db)

here::i_am("code/fig2A_ORA.R")
output.path <- here("output/fig2/fig2A_ORA")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Universe: the 7,762 genes of the frozen unified SE that the NMF was run on
universe <- unique(SummarizedExperiment::rowData(readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds")))$SYMBOL)


# CTP order + top-100 marker gene lists from rC3TP ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
               "B-Epi", "B-RenEpi",
               "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
ctp.order <- intersect(ctp.order, names(ctp_weights))

ctp_genes <- map(ctp_weights[ctp.order], rownames)


# Per-CTP GO:BP ORA ####
gobp_ego <- map(ctp_genes, ~ enrichGO(.x, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP",
                                      universe = universe, pvalueCutoff = 0.05, qvalueCutoff = 1))
gobp_res <- imap_dfr(gobp_ego, ~ as_tibble(.x@result) %>%
                       mutate(comparison = .y, pathway = Description, padj = p.adjust))
gobp_simple <- imap_dfr(gobp_ego[map_lgl(gobp_ego, ~ any(.x@result$p.adjust < 0.05))],
                        ~ as_tibble(simplify(.x)@result) %>%
                          mutate(comparison = .y, pathway = Description, padj = p.adjust))

write_csv(gobp_res, here(output.path, "ORA_C5_GOBP_results.csv"))
write_csv(gobp_simple, here(output.path, "ORA_C5_GOBP_simplified.csv"))


# Display names  ####
pathway.labels <- c(
  "Rna processing"                    = "RNA processing",
  "Acute phase response"              = "Acute-phase response",
  "Dna recombination"                 = "DNA recombination",
  "Adenylate cyclase-modulating g protein-coupled receptor signaling pathway" =
    "cAMP–GPCR signaling",
  "Regulatory ncrna-mediated post-transcriptional gene silencing" = "ncRNA-mediated PTGS",
  "Cilium movement involved in cell motility" = "Cilium mvmt. in cell motility",
  "Positive regulation of immune response"    = "Pos. reg. of immune resp.",
  "Inorganic ion transmembrane transport"     = "Inorganic ion TM transport",
  "Regulation of hormone secretion"           = "Reg. of hormone secretion",
  "Antibacterial humoral response"            = "Antibacterial humoral resp.",
  "Chemical synaptic transmission"            = "Chemical synaptic transm.",
  "Acute inflammatory response"               = "Acute inflammatory resp.",
  "Embryonic organ development"               = "Embryonic organ dev.",
  "Skeletal system development"               = "Skeletal system dev.",
  "Mitotic cell cycle process"                = "Mitotic cell cycle"
)

ctp.class <- str_extract(ctp.order, "^[A-Z]+")
ctp.class <- factor(ctp.class, levels = unique(ctp.class))


# Heatmap helper ####
make_ora_heatmap <- function(df,
                             top.df             = df,
                             top.only           = NA_integer_,
                             adj.pval.threshold = 0.05,
                             col.order          = ctp.order,
                             type_label         = "ORA",
                             show.legend        = TRUE) {
  scores <- df %>% mutate(log10adjp = -log10(padj))

  if (!is.na(adj.pval.threshold)) {
    scores <- filter(scores, padj < adj.pval.threshold)
  }
  if (!is.na(top.only)) {
    top <- top.df %>%
      filter(padj < adj.pval.threshold) %>%
      group_by(comparison) %>%
      arrange(padj) %>%
      slice_head(n = top.only) %>%
      ungroup()
    scores <- filter(scores, pathway %in% top$pathway)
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

  # Stepwise row order: by the CTP each pathway is a top hit for
  row.order <- top %>%
    mutate(comparison = factor(comparison, levels = col.order)) %>%
    arrange(comparison, padj) %>%
    pull(pathway) %>%
    unique()
  mat <- mat[row.order, , drop = FALSE]
  ids <- if ("ID" %in% names(top.df)) top.df$ID[match(row.order, top.df$pathway)]

  # Sentence case
  rownames(mat) <- str_to_sentence(str_replace_all(rownames(mat), "_", " "))
  rownames(mat) <- recode(rownames(mat), !!!pathway.labels)

  # Drop pathways below threshold
  thresh <- -log10(adj.pval.threshold)
  keep   <- rowMaxs(mat) > thresh
  mat    <- mat[keep, , drop = FALSE]
  ids    <- ids[keep]

  col_fun <- colorRamp2(c(0, 1.3, 10),
                        c("white", "#DADAEB", "#3F007D"))

  Heatmap(
    mat,
    name                = type_label,
    rect_gp             = gpar(col = "gray60", lwd = 0.5),
    col                 = col_fun,
    column_split        = ctp.class,
    column_title        = NULL,
    column_gap          = unit(1, "mm"),
    row_title           = type_label,
    row_title_side      = "right",
    row_title_rot       = 0,
    row_title_gp        = gpar(fontsize = 8, fontface = "bold"),
    cluster_columns     = FALSE,
    cluster_rows        = FALSE,
    width               = unit(4 * ncol(mat), "mm"),
    height              = unit(3.5 * nrow(mat), "mm"),
    right_annotation    = if (!is.null(ids)) rowAnnotation(id = anno_text(ids, gp = gpar(fontsize = 7, col = "gray40"))),
    row_names_side      = "left",
    row_names_gp        = gpar(fontsize = 8),
    column_names_gp     = gpar(fontsize = 8),
    column_names_rot    = 45,
    show_heatmap_legend = show.legend,
    heatmap_legend_param = list(
      title       = "-log10(adj. P)",
      at          = c(0, 5, 10),
      labels      = c("0", "5", "\u226510"),
      title_gp    = gpar(fontsize = 8, fontface = "bold"),
      grid_height = unit(3, "mm"),
      grid_width  = unit(3, "mm"),
      labels_gp   = gpar(fontsize = 8))
  )
}


# GO:BP heatmap, top 2 per CTP ####
h2 <- make_ora_heatmap(gobp_res, top.df = gobp_simple, top.only = 2, type_label = NULL)

base::saveRDS(list(ht = h2, lgd = list(color_mapping_legend(h2@matrix_color_mapping, plot = FALSE,
                                                             param = h2@matrix_legend_param))),
              here(output.path, "Fig2A_panel.rds"))


# Published signatures: Pearson r of GSVA score vs CTP score (median of TCGA, IM151, JR101) ####
sig_info <- read_csv(here("data/curated/published_signatures.csv"), show_col_types = FALSE) %>%
  distinct(signature, label, family) %>%
  filter(family != "JAVELIN Renal 101") %>%
  mutate(family = factor(recode(family, IMmotion150 = "IM150/151", IMmotion151 = "IM150/151", ClearCode34 = "CC34"),
                         levels = c("IM150/151", "CC34", "Clearseq")))

## BH-adjusted p of each Pearson r within dataset; labelled if q < 0.05 in all three ##
cor_long <- read_csv(here("output/3.10_score_published_signatures_gsva/CTP_signature_pearson.csv"),
                     show_col_types = FALSE) %>%
  filter(signature %in% sig_info$signature) %>%
  mutate(p = 2 * pt(-abs(r * sqrt((n - 2) / (1 - r^2))), n - 2)) %>%
  group_by(dataset) %>%
  mutate(q = p.adjust(p, "BH")) %>%
  ungroup()
write_csv(cor_long, here(output.path, "Signature_correlation_pearson_FDR.csv"))

cor_wide <- cor_long %>%
  group_by(CTP, signature) %>%
  summarise(r = median(r), sig = all(q < 0.05), .groups = "drop")

cor_mat <- cor_wide %>% dplyr::select(-sig) %>% pivot_wider(names_from = CTP, values_from = r) %>%
  column_to_rownames("signature") %>% as.matrix()
cor_mat <- cor_mat[sig_info$signature, ctp.order]
sig_mat <- cor_wide %>% dplyr::select(-r) %>% pivot_wider(names_from = CTP, values_from = sig) %>%
  column_to_rownames("signature") %>% as.matrix()

## Rows ordered by their best-matching CTP column; rows with max r < 0.4 last ##
sig_info <- sig_info %>%
  mutate(top_r = apply(cor_mat, 1, max),
         top   = if_else(top_r < 0.4, ncol(cor_mat) + 1L, max.col(cor_mat, ties.method = "first"))) %>%
  arrange(family, top, desc(top_r))
cor_mat <- cor_mat[sig_info$signature, ]
sig_mat <- sig_mat[rownames(cor_mat), colnames(cor_mat)]
cat("Tiles FDR < 0.05 in all three datasets:", sum(sig_mat), "/", length(sig_mat), "\n")

write.csv(cor_mat, here(output.path, "Signature_correlation_median_r.csv"))

h4 <- Heatmap(
  cor_mat,
  name                = "Pearson r",
  rect_gp             = gpar(col = "gray80", lwd = 0.5),
  col                 = colorRamp2(c(-1, 0, 1), c("#2166AC", "white", "#B2182B")),
  cell_fun            = local({
    cor_mat <- cor_mat; sig_mat <- sig_mat
    function(j, i, x, y, w, h, fill) {
      if (sig_mat[i, j]) grid.text(round(100 * abs(cor_mat[i, j])), x, y,
                                   gp = gpar(fontsize = 7, col = if (abs(cor_mat[i, j]) > 0.7) "white" else "black"))
    }
  }),
  right_annotation    = rowAnnotation(family = anno_block(gp = gpar(fill = NA, col = NA), labels = levels(sig_info$family),
                                                          labels_rot = 0, labels_just = "left", labels_offset = unit(1, "mm"),
                                                          labels_gp = gpar(fontsize = 8), width = unit(14, "mm"))),
  row_split           = sig_info$family,
  row_title           = NULL,
  row_gap             = unit(2.5, "mm"),
  row_labels          = sig_info$label,
  column_split        = ctp.class,
  column_title        = NULL,
  column_gap          = unit(1, "mm"),
  cluster_columns     = FALSE,
  cluster_rows        = FALSE,
  width               = unit(4 * ncol(cor_mat), "mm"),
  height              = unit(3.5 * nrow(cor_mat), "mm"),
  row_names_side      = "left",
  row_names_gp        = gpar(fontsize = 8),
  column_names_gp     = gpar(fontsize = 8),
  column_names_rot    = 45,
  heatmap_legend_param = list(
    at          = c(-1, -0.5, 0, 0.5, 1),
    title_gp    = gpar(fontsize = 8, fontface = "bold"),
    grid_width  = unit(3, "mm"),
    labels_gp   = gpar(fontsize = 8))
)

base::saveRDS(list(ht = h4, lgd = list(color_mapping_legend(h4@matrix_color_mapping, plot = FALSE,
                                                             param = h4@matrix_legend_param))),
              here(output.path, "Fig2F_panel.rds"))

sessionInfo()

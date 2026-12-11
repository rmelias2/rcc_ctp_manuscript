#' ---
#' title: Figure 3 — CTP × mutation associations across bulk cohorts
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panels:
#'   A. Dotplot of logistic-regression coefficients (CTP z-score → gene
#'      mutation status) faceted by gene, with point size by FDR bin and
#'      color by coefficient. TCGA + IM151 + JR101; gene-dataset pairs
#'      altered in <3% shaded, missing data marked x.
#'   B. Per-CTP boxplots (BAP1/R4, PBRM1/R2, TFE3/TFEB fusion/R5) colored by CTP
#'      utilization, plus matched ROC curves with AUC ± 95% CI (DeLong).
#'   C. Heatmap of CTP z-scores split by BAP1/PBRM1 co-mutation status
#'      (BAP1-only / PBRM1-only / DM / WT), restricted to samples with VHL
#'      status, with mutation-status track annotations and colored PBRM1 /
#'      WT subcluster branches (dendrograms and subclusters from 3.11; branches
#'      ordered by mean R1 CTPscore). One tumor per TCGA patient.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(scales)
library(ggpubr)
library(pROC)
library(ComplexHeatmap)
library(circlize)

set.seed(123)

here::i_am("code/fig3_mutation_panel.R")
output.path <- here("output/fig3/fig3_mutation_panel")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)
source(here("code/functions/first_tcga_sample.R"))


# Inputs ####
se   <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
se   <- se[, se$type == "Tumor"]
meta <- as.data.frame(colData(se))

zsc  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
util <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
mut  <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))

main_assoc <- read_csv(here("output/3.07_associate_ctps_mutations/main_cohorts_associations.csv"),
                       show_col_types = FALSE)


# Panel A — mutation dotplot ####
pattern_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                   "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                   "B-Epi", "B-RenEpi",
                   "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
gene_order    <- c("VHL", "PBRM1", "KDM5C", "TSC1", "PTEN", "BAP1",
                   "TP53", "CDKN2A", "SETD2", "NF2", "TFE3_TFEB_fusion")
dataset_order <- c("TCGA", "IM151", "JR101")

dot.df <- main_assoc %>%
  mutate(pattern = str_replace(CTP, "_", "-"),
         fdr.bin = case_when(adj.p <= 0.001 ~ "0.001",
                             adj.p <= 0.01  ~ "0.01",
                             adj.p <= 0.05  ~ "0.05",
                             TRUE           ~ "n.s")) %>%
  filter(pattern %in% pattern_order, gene %in% gene_order,
         cohort %in% dataset_order) %>%
  mutate(pattern = factor(pattern, levels = rev(pattern_order)),
         gene    = factor(gene, levels = gene_order),
         cohort  = factor(cohort, levels = dataset_order))

# Gene / dataset pairs with no mutation data, drawn as X
na.df <- expand_grid(pattern = factor(pattern_order, levels = rev(pattern_order)),
                     gene    = factor(gene_order, levels = gene_order),
                     cohort  = factor(dataset_order, levels = dataset_order)) %>%
  anti_join(dot.df, by = c("pattern", "gene", "cohort"))

# Alteration frequency per gene / dataset; columns below 3% are shaded
freq.df <- map_dfr(dataset_order, function(co) {
  ids <- intersect(first_tcga_sample(meta[meta$cohort == co, ])$sampleID, colnames(mut))
  tibble(gene = rownames(mut), cohort = co,
         n_alt = rowSums(mut[, ids] == "Alt", na.rm = TRUE),
         n     = rowSums(!is.na(mut[, ids])),
         freq  = n_alt / n)
})
write_csv(freq.df, here(output.path, "Fig3A_alteration_frequency.csv"))

low.df <- freq.df %>%
  filter(gene %in% gene_order, n > 0, freq < 0.03) %>%
  expand_grid(pattern = pattern_order) %>%
  mutate(pattern = factor(pattern, levels = rev(pattern_order)),
         gene    = factor(gene, levels = gene_order),
         cohort  = factor(cohort, levels = dataset_order))

p_dot <- ggplot(dot.df, aes(x = cohort, y = pattern)) +
  geom_tile(data = low.df, aes(fill = "Altered in <3%"), width = 1, height = 1) +
  scale_fill_manual(values = "gray88", name = NULL,
                    guide = guide_legend(keywidth = unit(0.3, "cm"), keyheight = unit(0.3, "cm"))) +
  geom_hline(yintercept = c(5.5, 7.5, 11.5), color = "gray70", linewidth = 0.3) +
  geom_point(data = na.df, shape = 4, size = 1, color = "gray50") +
  geom_point(aes(size = fdr.bin, color = estimate)) +
  scale_size_manual(name = "FDR",
                    values = c("n.s" = 0.5, "0.05" = 1.2, "0.01" = 1.9, "0.001" = 2.6),
                    labels = c("≤0.001", "≤0.01", "≤0.05", "n.s."),
                    guide  = guide_legend(keywidth = unit(0.3, "cm"),
                                          keyheight = unit(0.3, "cm"))) +
  scale_color_gradient2(name = "Coef",
                        low = "blue", mid = "white", high = "red",
                        midpoint = 0, limits = c(-0.5, 0.5), oob = squish,
                        guide = guide_colorbar(barwidth = unit(0.3, "cm"),
                                               barheight = unit(1.5, "cm"))) +
  facet_wrap(~gene, nrow = 1, strip.position = "top", drop = FALSE,
             labeller = as_labeller(function(x) recode(x, TFE3_TFEB_fusion = "TFE3/B\nfusion", CDKN2A = "CDKN2A\nmut/del"))) +
  scale_x_discrete(limits = dataset_order) +
  theme_minimal(base_size = 8) +
  theme(axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                        size = 8, color = "black"),
        axis.text.y      = element_text(size = 8, color = "black"),
        strip.text.x     = element_text(size = 8, face = "bold"),
        legend.title     = element_text(size = 8),
        legend.text      = element_text(size = 8),
        panel.border     = element_rect(color = "black", fill = NA),
        panel.spacing.x  = unit(0.1, "cm"),
        panel.grid       = element_blank(),
        axis.title       = element_blank())

saveRDS(p_dot, here(output.path, "Fig3A_panel.rds"))


# Panel B — boxplots + ROC for BAP1/R4, PBRM1/R2, TFE3/TFEB fusion/R5 ####
zsc.df  <- as.data.frame(t(zsc));  zsc.df$sampleID  <- rownames(zsc.df)
util.df <- as.data.frame(t(util)); util.df$sampleID <- rownames(util.df)

mut.df <- as.data.frame(t(mut))
mut.df$sampleID <- rownames(mut.df)

plot_data <- meta %>%
  left_join(zsc.df,  by = "sampleID") %>%
  left_join(util.df, by = "sampleID") %>%
  left_join(mut.df,  by = "sampleID") %>%
  filter(!is.na(VHL)) %>%
  first_tcga_sample() %>%
  mutate(across(ends_with("_util"), as.character),
         BAP1_bin  = ifelse(BAP1  != "Wt", 1, 0),
         PBRM1_bin = ifelse(PBRM1 != "Wt", 1, 0),
         TFE3_bin  = ifelse(TFE3_TFEB_fusion != "Wt", 1, 0))

ctp_box <- function(d, gene, ctp, util_col, lab = gene) {
  ggplot(d, aes(x = .data[[gene]], y = .data[[ctp]])) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
                 color = "black", fill = "white") +
    geom_jitter(aes(color = .data[[util_col]]), size = 0.45,
                width = 0.15, alpha = 0.6) +
    scale_color_manual(values = c("1" = "#CB181D", "0" = "grey70"),
                       labels = c("0" = "n.s.", "1" = "sig"), name = "CTP utilization",
                       guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    stat_compare_means(method = "wilcox.test", label = "p.signif",
                       size = 8 / .pt, hide.ns = TRUE,
                       label.x.npc = "middle", label.y.npc = 0.9) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2))) +
    labs(title = paste(lab, "vs", ctp), x = lab) +
    theme_bw(base_size = 8) +
    theme(panel.grid       = element_blank(),
          axis.title       = element_text(size = 8),
          axis.text        = element_text(size = 8, color = "black"),
          strip.background = element_blank(),
          legend.position  = "right",
          legend.title     = element_text(size = 8),
          legend.text      = element_text(size = 8),
          plot.title       = element_text(size = 8, face = "bold", hjust = 0.5)) +
    coord_cartesian(clip = "off")
}

ctp_roc <- function(d, bin, predictor, title) {
  roc_obj <- roc(response = d[[bin]], predictor = d[[predictor]],
                 levels = c(0, 1), direction = "auto", quiet = TRUE)
  ci_res  <- ci.auc(roc_obj)
  auc_txt <- paste0("AUC: ", round(ci_res[2], 2), "\n(",
                    round(ci_res[1], 2), "-", round(ci_res[3], 2), ")")
  ggroc(roc_obj, color = "#CB181D", linewidth = 0.6, legacy.axes = TRUE) +
    geom_abline(intercept = 0, slope = 1, color = "grey50", linetype = "dashed") +
    annotate("text", x = 1, y = 0.05, label = auc_txt,
             size = 8 / .pt, hjust = 1, vjust = 0, lineheight = 0.9) +
    scale_x_continuous(breaks = c(0, 0.5, 1)) +
    scale_y_continuous(breaks = c(0, 0.5, 1)) +
    labs(x = "1 - Specificity", y = "Sensitivity", title = title) +
    theme_bw(base_size = 8) +
    theme(panel.grid = element_blank(),
          axis.title = element_text(size = 8),
          axis.text  = element_text(size = 8, color = "black"),
          plot.title = element_text(size = 8, hjust = 0.5, face = "bold"))
}

mitf_data <- plot_data %>% filter(!is.na(TFE3_TFEB_fusion))

box1 <- ctp_box(plot_data, "BAP1",  "R4", "R4_util")
box2 <- ctp_box(plot_data, "PBRM1", "R2", "R2_util")
box3 <- ctp_box(mitf_data, "TFE3_TFEB_fusion", "R5", "R5_util", lab = "TFE3/B")
roc1 <- ctp_roc(plot_data, "BAP1_bin",  "R4", "BAP1 Prediction")
roc2 <- ctp_roc(plot_data, "PBRM1_bin", "R2", "PBRM1 Prediction")
roc3 <- ctp_roc(mitf_data, "TFE3_bin",  "R5", "TFE3 Prediction")

saveRDS(list(box1, roc1, box2, roc2, box3, roc3), here(output.path, "Fig3B_panels.rds"))


# Panel C — BAP1/PBRM1 stratified CTP heatmap ####
mut.matrix <- mut[, !is.na(mut["VHL", ])]
mut.matrix <- mut.matrix[, first_tcga_sample(tibble(sampleID = colnames(mut.matrix)))$sampleID]
zsc.sub    <- zsc[, colnames(mut.matrix)]

mut_df <- as.data.frame(t(mut.matrix))
mut_df$sampleID <- rownames(mut_df)
mut_df <- mut_df %>%
  mutate(BAP1_PBRM1 = case_when(BAP1 == "Alt" & PBRM1 == "Alt" ~ "DM",
                                BAP1 == "Alt"                  ~ "BAP1",
                                PBRM1 == "Alt"                 ~ "PBRM1",
                                TRUE                           ~ "WT"),
         BAP1_PBRM1 = factor(BAP1_PBRM1, levels = c("BAP1", "PBRM1", "DM", "WT")))

anno_genes <- c("VHL", "PBRM1", "BAP1", "SETD2", "TSC1", "PTEN",
                "TP53", "CDKN2A", "NF2", "TFE3_TFEB_fusion")
all_mut_mat <- mut.matrix[anno_genes, mut_df$sampleID]
all_mut_mat[is.na(all_mut_mat)] <- "NA"

mut_anno <- setNames(lapply(rownames(all_mut_mat), function(g) all_mut_mat[g, ]),
                     rownames(all_mut_mat))
mut_cols <- setNames(rep(list(c("Alt" = "#D7191C", "Wt" = "gray90", "NA" = "gray65")),
                         length(rownames(all_mut_mat))),
                     rownames(all_mut_mat))

ha <- HeatmapAnnotation(df = mut_anno, col = mut_cols, na_col = "white",
                        show_legend = FALSE,
                        annotation_label = recode(rownames(all_mut_mat), TFE3_TFEB_fusion = "TFE3/B fusion"),
                        annotation_name_gp = gpar(fontsize = 8),
                        simple_anno_size   = unit(0.25, "cm"))

mat_C        <- zsc.sub[c("R1", "R2", "R3", "R4", "R5", "R6", "MP-Prolif"), ]
rowsplit_vec <- c(rep("aRCC", 6), "MP")

col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))

## Group dendrograms and subcluster colors from 3.11 ##
dends <- readRDS(here("output/3.11_define_bap1_pbrm1_subclusters/group_dendrograms.rds"))
key   <- read_csv(here("output/3.11_define_bap1_pbrm1_subclusters/subcluster_key.csv"), show_col_types = FALSE)
branch.cols <- split(key$color, key$BAP1_PBRM1)
subcl.key <- read_csv(here("output/3.11_define_bap1_pbrm1_subclusters/subclusters.csv"), show_col_types = FALSE)

# Rotate branches so the side with the higher mean R1 CTPscore is on the left
order_by_R1 <- function(hc) {
  r1 <- zsc.sub["R1", hc$labels]
  leaves <- vector("list", nrow(hc$merge))
  for (i in seq_len(nrow(hc$merge))) {
    s <- map(hc$merge[i, ], ~ if (.x < 0) -.x else leaves[[.x]])
    if (mean(r1[s[[1]]]) < mean(r1[s[[2]]])) s <- rev(s)
    leaves[[i]] <- unlist(s)
  }
  ord <- hc$labels[leaves[[length(leaves)]]]
  d <- dendextend::rotate(as.dendrogram(hc), ord)
  stopifnot(identical(labels(d), ord))
  d
}

ward_dendsort <- function(m) {
  g  <- unique(as.character(mut_df$BAP1_PBRM1[match(rownames(m), mut_df$sampleID)]))
  hc <- dends[[g]]
  stopifnot(identical(hc$labels, rownames(m)))
  if (!g %in% names(branch.cols)) return(order_by_R1(hc))
  cl <- dendextend::cutree(order_by_R1(hc), k = length(branch.cols[[g]]), order_clusters_as_data = FALSE)
  node.cols <- subcl.key$color[match(names(cl)[!duplicated(cl)], subcl.key$sampleID)]
  d <- dendextend::color_branches(order_by_R1(hc), k = length(branch.cols[[g]]), col = node.cols)
  dendrapply(d, function(n) {
    if (!is.null(attr(n, "edgePar")$col)) attr(n, "edgePar")$lwd <- 2
    n
  })
}

mut.legend <- Legend(labels = c("Alt", "Wt", "NA"),
                     title = "Alt Status",
                     legend_gp = gpar(fill = c("Alt" = "#D7191C", "Wt" = "gray90", "NA" = "gray65")),
                     border = "black",
                     grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                     title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                     ncol = 1)
lg <- key %>%
  distinct(BAP1_PBRM1, subcluster, color) %>%
  arrange(BAP1_PBRM1, factor(subcluster, levels = c("R1/R2", "R3/MP-Prolif", "R1-R4", "MP-Prolif only", "R5/R6", "Other")))
branch.legend <- Legend(labels = paste0(lg$BAP1_PBRM1, ": ", lg$subcluster),
                        title = "Subcluster", type = "lines",
                        legend_gp = gpar(col = lg$color, lwd = 2),
                        title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8))
ctp.legend <- Legend(col_fun = col_fun, title = "CTPscore",
                     grid_width = unit(2, "mm"),
                     title_gp = gpar(fontsize = 8),
                     labels_gp = gpar(fontsize = 8))

h_C <- Heatmap(mat_C,
               show_column_names = FALSE,
               col               = col_fun,
               name              = "CTPscore",
               column_dend_height = unit(10, "mm"),
               column_split      = mut_df$BAP1_PBRM1,
               cluster_columns   = ward_dendsort,
               cluster_column_slices = FALSE,
               column_dend_reorder = FALSE,
               show_heatmap_legend = FALSE,
               cluster_rows      = FALSE,
               row_split         = rowsplit_vec,
               row_title         = NULL,
               top_annotation    = ha,
               row_names_gp      = gpar(fontsize = 8),
               column_title_gp   = gpar(fontsize = 8, fontface = "bold"))

gC <- grid.grabExpr(draw(h_C, annotation_legend_list = list(mut.legend, ctp.legend, branch.legend)),
                    width = 18.6 / 2.54, height = 8.4 / 2.54)
saveRDS(gC, here(output.path, "Fig3C_panel.rds"))

sessionInfo()

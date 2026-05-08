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
#' Three panels in one script:
#'   A. Dotplot of logistic-regression coefficients (CTP z-score → gene
#'      mutation status) faceted by CTP, with point size by FDR bin and
#'      color by coefficient. TCGA + IM151 + JR101.
#'   B. Combined panel: per-CTP boxplots (BAP1/R4, PBRM1/R2, MITF/R5)
#'      colored by CTP utilization, plus matched ROC curves with AUC ±
#'      95% CI (DeLong).
#'   C. Heatmap of CTP z-scores split by BAP1/PBRM1 co-mutation status
#'      (BAP1-only / PBRM1-only / DM / WT), restricted to VHL-mutant
#'      samples, with mutation-status track annotations.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(scales)
library(ggpubr)
library(pROC)
library(patchwork)
library(ComplexHeatmap)
library(circlize)
library(dendsort)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/fig3_mutation_panel.R")
output.path <- here("output/fig3_mutation_panel")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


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
                   "TP53", "CDKN2A", "SETD2")
dataset_order <- c("TCGA", "IM151", "JR101")

dot.df <- main_assoc %>%
  mutate(pattern = str_replace(CTP, "_", "-"),
         fdr.bin = case_when(adj.p <= 0.001 ~ "0.001",
                             adj.p <= 0.01  ~ "0.01",
                             adj.p <= 0.05  ~ "0.05",
                             TRUE           ~ "n.s")) %>%
  filter(pattern %in% pattern_order, gene %in% gene_order,
         cohort %in% dataset_order) %>%
  mutate(pattern = factor(pattern, levels = pattern_order),
         gene    = factor(gene, levels = rev(gene_order)),
         cohort  = factor(cohort, levels = dataset_order))

p_dot <- ggplot(dot.df, aes(x = cohort, y = gene)) +
  geom_point(aes(size = fdr.bin, color = estimate)) +
  scale_size_manual(name = "FDR",
                    values = c("n.s" = 0.5, "0.05" = 1, "0.01" = 1.5, "0.001" = 2),
                    labels = c("≤0.001", "≤0.01", "≤0.05", "n.s"),
                    guide  = guide_legend(keywidth = unit(0.3, "cm"),
                                          keyheight = unit(0.3, "cm"),
                                          title.theme = element_text(size = 8),
                                          label.theme = element_text(size = 6))) +
  scale_color_gradient2(name = "Coef",
                        low = "blue", mid = "white", high = "red",
                        midpoint = 0, limits = c(-0.5, 0.5), oob = squish,
                        guide = guide_colorbar(barwidth = unit(0.3, "cm"),
                                               barheight = unit(2, "cm"),
                                               title.theme = element_text(size = 8),
                                               label.theme = element_text(size = 6))) +
  facet_wrap(~pattern, nrow = 1, scales = "free_x", strip.position = "top") +
  scale_x_discrete(position = "bottom") +
  theme_minimal() +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1,
                                        size = 8, face = "plain"),
        axis.ticks.x     = element_blank(),
        strip.placement  = "outside",
        strip.background = element_blank(),
        panel.border     = element_rect(color = "black", fill = NA),
        strip.text.x     = element_text(angle = -45, hjust = 1.2, vjust = 1,
                                        size = 8, face = "bold"),
        axis.text.y      = element_text(size = 9, face = "plain"),
        panel.spacing.x  = unit(0.1, "cm"),
        panel.grid       = element_blank(),
        axis.title       = element_blank()) +
  labs(y = NULL)

ggsave(here(output.path, "CTP_mutation_dotplot.pdf"),
       plot = p_dot, width = 9, height = 3,
       device = cairo_pdf, fallback_resolution = 500)


# Panel B — boxplots + ROC for BAP1/R4, PBRM1/R2, MITF/R5 ####
zsc.df  <- as.data.frame(t(zsc));  zsc.df$sampleID  <- rownames(zsc.df)
util.df <- as.data.frame(t(util)); util.df$sampleID <- rownames(util.df)
colnames(util.df) <- sub("_util$", "_util", colnames(util.df))

mut.df <- as.data.frame(t(mut))
mut.df$sampleID <- rownames(mut.df)

plot_data <- meta %>%
  left_join(zsc.df,  by = "sampleID") %>%
  left_join(util.df, by = "sampleID") %>%
  left_join(mut.df,  by = "sampleID") %>%
  filter(!is.na(VHL)) %>%
  mutate(across(ends_with("_util"), as.character),
         BAP1_bin  = ifelse(BAP1  != "Wt", 1, 0),
         PBRM1_bin = ifelse(PBRM1 != "Wt", 1, 0),
         TFE3_bin  = ifelse(MITF  != "Wt", 1, 0))

ctp_box <- function(d, gene, ctp, util_col) {
  ggplot(d, aes(x = .data[[gene]], y = .data[[ctp]])) +
    geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
                 color = "black", fill = "white") +
    geom_jitter(aes(color = .data[[util_col]]), size = 0.4,
                width = 0.15, alpha = 0.6) +
    scale_color_manual(values = c("1" = "#CB181D", "0" = "grey70"),
                       labels = c("0" = "n.s.", "1" = "sig"), name = "CTP") +
    stat_compare_means(method = "wilcox.test", label = "p.signif",
                       size = 2.2, hide.ns = TRUE,
                       label.x.npc = "middle", label.y.npc = 0.95) +
    labs(title = paste(gene, "vs", ctp)) +
    theme_bw(base_size = 8) +
    theme(panel.grid       = element_blank(),
          axis.title.y     = element_text(size = 8),
          axis.text.x      = element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
          axis.text.y      = element_text(size = 7),
          strip.background = element_blank(),
          legend.position  = "right",
          plot.title       = element_text(size = 9, face = "bold", hjust = 0.5)) +
    coord_cartesian(clip = "off")
}

ctp_roc <- function(d, bin, predictor, title) {
  roc_obj <- roc(response = d[[bin]], predictor = d[[predictor]],
                 levels = c(0, 1), direction = "auto", quiet = TRUE)
  ci_res  <- ci.auc(roc_obj)
  auc_txt <- paste0("AUC: ", round(ci_res[2], 2), "\n(",
                    round(ci_res[1], 2), "-", round(ci_res[3], 2), ")")
  ggroc(roc_obj, color = "#CB181D", size = 1, legacy.axes = TRUE) +
    geom_abline(intercept = 0, slope = 1, color = "grey50", linetype = "dashed") +
    annotate("text", x = 0.35, y = 0.25, label = auc_txt,
             size = 2.5, fontface = "bold", hjust = 0) +
    labs(x = "1 - Specificity", y = "Sensitivity", title = title) +
    theme_bw(base_size = 8) +
    theme(panel.grid = element_blank(),
          axis.text  = element_text(size = 7),
          plot.title = element_text(size = 8, hjust = 0.5, face = "bold"))
}

mitf_data <- plot_data %>% filter(!is.na(MITF))

box1 <- ctp_box(plot_data, "BAP1",  "R4", "R4_util")
box2 <- ctp_box(plot_data, "PBRM1", "R2", "R2_util")
box3 <- ctp_box(mitf_data, "MITF",  "R5", "R5_util")
roc1 <- ctp_roc(plot_data, "BAP1_bin",  "R4", "BAP1 Prediction")
roc2 <- ctp_roc(plot_data, "PBRM1_bin", "R2", "PBRM1 Prediction")
roc3 <- ctp_roc(mitf_data, "TFE3_bin",  "R5", "TFE3 Prediction")

panel_B <- ((box1 | box2 | box3) / (roc1 | roc2 | roc3)) +
  plot_layout(guides = "collect", heights = c(1, 1)) &
  theme(legend.position = "right")

ggsave(here(output.path, "combined_panel.pdf"),
       plot = panel_B, width = 5, height = 3.5)


# Panel C — BAP1/PBRM1 stratified CTP heatmap ####
mut.matrix <- mut[, !is.na(mut["VHL", ])]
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
                "TP53", "CDKN2A", "NF2", "MITF")
all_mut_mat <- mut.matrix[anno_genes, mut_df$sampleID]
all_mut_mat[is.na(all_mut_mat)] <- "NA"

mut_anno <- setNames(lapply(rownames(all_mut_mat), function(g) all_mut_mat[g, ]),
                     rownames(all_mut_mat))
mut_cols <- setNames(rep(list(c("Alt" = "red", "Wt" = "gray40", "NA" = "gray80")),
                         length(rownames(all_mut_mat))),
                     rownames(all_mut_mat))

ha <- HeatmapAnnotation(df = mut_anno, col = mut_cols, na_col = "white",
                        show_legend = FALSE,
                        annotation_name_gp = gpar(fontsize = 6),
                        simple_anno_size   = unit(0.2, "cm"))

mat_C        <- zsc.sub[c("R1", "R2", "R3", "R4", "R5", "R6", "MP-Prolif"), ]
rowsplit_vec <- c(rep("aRCC", 6), "MP")

col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))

ward_dendsort <- function(m) {
  hc <- hclust(dist(m, method = "euclidean"), method = "ward.D")
  dendsort::dendsort(hc, type = "average")
}

mut.legend <- Legend(labels = c("Alt", "Wt", "NA"),
                     title = "Alt Status",
                     legend_gp = gpar(fill = c("Alt" = "red", "Wt" = "gray40", "NA" = "gray80")),
                     border = "black",
                     grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                     title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                     ncol = 1)
ctp.legend <- Legend(col_fun = col_fun, title = "CTPscore",
                     grid_width = unit(2, "mm"),
                     title_gp = gpar(fontsize = 8),
                     labels_gp = gpar(fontsize = 6))

h_C <- Heatmap(mat_C,
               show_column_names = FALSE,
               col               = col_fun,
               name              = "CTPscore",
               column_dend_height = unit(10, "mm"),
               column_split      = mut_df$BAP1_PBRM1,
               cluster_columns   = ward_dendsort,
               show_heatmap_legend = FALSE,
               cluster_rows      = FALSE,
               row_split         = rowsplit_vec,
               top_annotation    = ha,
               column_title_rot  = 45)

pdf(here(output.path, "BAP1_PBRM1vsCTP.pdf"), width = 5, height = 3.5)
draw(h_C, annotation_legend_list = list(mut.legend, ctp.legend))
dev.off()

sessionInfo()

#' ---
#' title: Figure S2 — CTPscore distributions, utilization heatmap, and per-sample histogram
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: per-CTP density plot of real (per-cohort) z-scores overlaid
#' with a freshly-permuted null (gene-wise shuffle, 10 reps, z-normalized
#' against real null params).
#' Panel B: side-by-side ComplexHeatmap of per-sample CTP z-scores and
#' binary utilization calls (with a per-CTP fraction-utilized barplot).
#' Panel C: histogram of N utilized CTPs per sample, with median/IQR.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(scales)
library(matrixStats)
library(rC3TP)

source(here("code/functions/heatmap_cluster.R"))

set.seed(123)

here::i_am("code/figS2_CTPscore_distributions_and_utilization.R")
output.path <- here("output/figS2_CTPscore_distributions_and_utilization")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
mat  <- assays(se)[["log2tpm"]]
meta <- as.data.frame(colData(se))

zsc         <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
util        <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
null_params <- read.csv(here("output/3.01_score_ctps_bulk/CTP_null_params.csv"))

zsc  <- zsc[, meta$sampleID]
util <- util[, meta$sampleID]
rownames(util) <- sub("_util$", "", rownames(util))


# Canonical CTP order ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Ychr", "MP-Cilia", "MP-Trans", "MP-Unch",
               "TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma",
               "B-RenEpi", "B-Epi")
ctp.order <- intersect(ctp.order, rownames(zsc))


# Panel A — CTPscore distribution overlay ####
genewise_permutation <- function(m, reps = 10) {
  do.call(cbind, replicate(reps, t(apply(m, 1, sample)), simplify = FALSE))
}
rand_mat     <- genewise_permutation(mat, reps = 10)
rand_scores  <- ctp_score(rand_mat, weights = ctp_weights)

mu  <- setNames(null_params$null_mean, null_params$ctp)[rownames(rand_scores)]
sdv <- setNames(null_params$null_sd,   null_params$ctp)[rownames(rand_scores)]
rand_zscores <- (rand_scores - mu) / sdv

real_long <- as.data.frame(zsc) %>%
  rownames_to_column("CTP") %>%
  pivot_longer(-CTP, names_to = "sampleID", values_to = "Value") %>%
  left_join(meta, by = "sampleID")

rand_long <- as.data.frame(rand_zscores) %>%
  rownames_to_column("CTP") %>%
  pivot_longer(-CTP, names_to = "sampleID", values_to = "Value") %>%
  mutate(dataset = "Permuted")

all_long <- bind_rows(real_long, rand_long) %>%
  mutate(CTP     = factor(CTP, levels = ctp.order),
         dataset = factor(dataset, levels = c("IM151", "TCGA", "JR101", "Permuted")))

ds_cols <- c(IM151 = "red", TCGA = "darkgreen", JR101 = "blue", Permuted = "black")

g_overlay <- ggplot(all_long, aes(x = Value, color = dataset, fill = dataset)) +
  geom_density(alpha = 0.3, size = 0.2) +
  facet_wrap(~CTP, scales = "free_x", ncol = 3) +
  scale_color_manual(values = ds_cols) +
  scale_fill_manual( values = ds_cols) +
  labs(x = "CTPscore (z)", y = "Density",
       color = "Dataset", fill = "Dataset") +
  theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid  = element_blank())

ggsave(here(output.path, "CTP_distribution_overlay.pdf"),
       plot = g_overlay, width = 4, height = 5, dpi = 300)


# Panel B — combined CTP z-score + utilization heatmap ####
clust <- heatmap_cluster(zsc)

ds_anno_cols <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
ha <- HeatmapAnnotation(Dataset = meta$dataset,
                        col = list(Dataset = ds_anno_cols),
                        show_legend = FALSE)

col_zsc  <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
col_util <- colorRamp2(c(0, 1),     c("gray", "red"))

h_zsc <- Heatmap(
  zsc, top_annotation = ha,
  show_column_names   = FALSE,
  col                 = col_zsc,
  cluster_columns     = clust$col_dend,
  name                = "CTPscore",
  show_row_names      = TRUE,
  show_heatmap_legend = FALSE,
  row_names_side      = "left",
  row_order           = ctp.order,
  row_names_gp        = gpar(fontsize = 8),
  show_column_dend    = FALSE,
  raster_quality      = 10
)

frac_on   <- rowMeans(util, na.rm = TRUE)
frac_anno <- rowAnnotation(
  "% CTP Util" = anno_barplot(
    frac_on, gp = gpar(fill = "red"), border = FALSE,
    width = unit(1.2, "cm"),
    axis_param = list(side = "bottom",
                      at = c(0, 0.25, 0.5, 0.75, 1),
                      labels = c("0", "0.25", "0.5", "0.75", "1"),
                      gp = gpar(fontsize = 6)))
)

h_util <- Heatmap(
  util, name = "CTP Utilization",
  col                 = col_util,
  cluster_columns     = clust$col_dend,
  na_col              = "grey95",
  show_heatmap_legend = FALSE,
  top_annotation      = ha,
  right_annotation    = frac_anno,
  cluster_rows        = FALSE,
  show_column_names   = FALSE,
  row_names_side      = "left",
  show_column_dend    = FALSE,
  row_names_gp        = gpar(fontsize = 8),
  column_title_gp     = gpar(fontsize = 8),
  row_order           = ctp.order,
  raster_quality      = 10
)

combined <- h_zsc + h_util

ctp.legend <- Legend(col_fun = col_zsc, title = "CTPscore",
                     direction = "horizontal", grid_width = unit(2, "mm"),
                     title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8))
util.legend <- Legend(labels = c("Sig", "N.S."), title = "CTP Util",
                      direction = "horizontal",
                      legend_gp = gpar(fill = c(Sig = "red", "N.S." = "gray")),
                      border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                      ncol = 1)
ds.legend <- Legend(labels = c("IM151", "JR101", "TCGA"), title = "Dataset",
                    direction = "horizontal",
                    legend_gp = gpar(fill = ds_anno_cols), border = "black",
                    grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                    title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                    ncol = 1)

pdf(here(output.path, "Combined_CTPUtil_Score.pdf"), width = 4, height = 3)
draw(combined,
     annotation_legend_list = list(ctp.legend, util.legend, ds.legend),
     annotation_legend_side = "bottom")
dev.off()


# Panel C — per-sample utilization histogram ####
sample_util <- colSums(util, na.rm = TRUE)
sample_df   <- tibble(sample = names(sample_util), n_ctps = sample_util)

med <- round(median(sample_df$n_ctps, na.rm = TRUE), 2)
qv  <- quantile(sample_df$n_ctps, probs = c(0.25, 0.75), na.rm = TRUE)
stats_label <- paste0("Median: ", med,
                      "\nIQR: ", round(qv[1], 2), " - ", round(qv[2], 2))

g_hist <- ggplot(sample_df, aes(x = n_ctps)) +
  geom_histogram(binwidth = 1, fill = "steelblue", color = "black", alpha = 0.9) +
  annotate("text", x = Inf, y = Inf, label = stats_label,
           hjust = 1.1, vjust = 1.5, size = 3.5, fontface = "italic") +
  scale_x_continuous(breaks = pretty_breaks(),
                     expand = expansion(mult = c(0.01, 0.05))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
  theme_classic(base_size = 8) +
  labs(x = "N Utilized CTPs", y = "Samples") +
  theme(axis.text   = element_text(color = "black"),
        axis.title  = element_text(face = "bold"),
        plot.margin = margin(10, 10, 10, 10))

ggsave(plot = g_hist, filename = "CTP_utilization_per_sample_histogram.pdf",
       path = output.path, width = 2, height = 2)
ggsave(plot = g_hist, filename = "CTP_utilization_per_sample_histogram.png",
       path = output.path, width = 2, height = 2, dpi = 600)

sessionInfo()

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
#' Panel A: histograms of R1 and MP-Prolif z-scores in each dataset, overlaid
#' on the dataset's gene-wise permuted null (black).
#' Panel B: side-by-side ComplexHeatmap of per-sample CTP z-scores and
#' binary utilization calls (with a per-CTP fraction-utilized barplot).
#' Panel C: histogram of N utilized CTPs per sample, with median/IQR.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(scales)

source(here("code/functions/heatmap_cluster.R"))
source(here("code/functions/ctp_null_zscores.R"))

set.seed(123)

here::i_am("code/figS2_CTPscore_distributions_and_utilization.R")
output.path <- here("output/figS2/figS2_CTPscore_distributions_and_utilization")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
mat  <- assays(se)[["log2tpm"]]
meta <- as.data.frame(colData(se))

zsc         <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
util        <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
null_ref    <- read.csv(here("output/3.01_score_ctps_bulk/CTP_null_params_by_dataset.csv"))
topgenes    <- rC3TP::ctp_weights

zsc  <- zsc[, meta$sampleID]
util <- util[, meta$sampleID]
rownames(util) <- sub("_util$", "", rownames(util))


#  CTP order ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Ychr", "MP-Cilia", "MP-Trans", "MP-Unch",
               "TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma",
               "B-RenEpi", "B-Epi")
ctp.order <- intersect(ctp.order, rownames(zsc))


# Panel A — R1 and MP-Prolif CTPscore densities vs permuted null, by dataset ####
panel_ctps <- c("R1", "MP-Prolif")
ds_levels  <- c("IM151", "TCGA", "JR101")

real_long <- as.data.frame(zsc) %>%
  rownames_to_column("CTP") %>%
  pivot_longer(-CTP, names_to = "sampleID", values_to = "Value") %>%
  left_join(meta, by = "sampleID")

dens_long <- real_long %>%
  filter(CTP %in% panel_ctps) %>%
  mutate(CTP     = factor(CTP, levels = panel_ctps),
         dataset = factor(dataset, levels = ds_levels))

## Null z-scores: regenerate each dataset's permuted null as scored in 3.01 ##
null_long <- lapply(ds_levels, function(ds) {
  null_z <- ctp_null_zscores(mat[, meta$cohort == ds], topgenes, n_perm = 30, seed = 1)

  # Must be the null behind the saved z-scores
  null_par <- attr(null_z, "null_params")
  ref      <- null_ref[null_ref$dataset == ds, ]
  ref      <- ref[match(null_par$ctp, ref$ctp), ]
  stopifnot(isTRUE(all.equal(null_par$null_mean, ref$null_mean)),
            isTRUE(all.equal(null_par$null_sd,   ref$null_sd)))

  as.data.frame(t(null_z[panel_ctps, , drop = FALSE])) %>%
    pivot_longer(everything(), names_to = "CTP", values_to = "Value") %>%
    mutate(dataset = ds)
}) %>%
  bind_rows() %>%
  mutate(CTP     = factor(CTP, levels = panel_ctps),
         dataset = factor(dataset, levels = ds_levels))

# Null generation used the RNG
set.seed(123)

print(dens_long %>% count(dataset, CTP, name = "n_observed") %>%
        left_join(null_long %>% count(dataset, CTP, name = "n_null"),
                  by = c("dataset", "CTP")))

ds_cols <- c(IM151 = "red", TCGA = "darkgreen", JR101 = "blue")

# Legend entries, in display order; the null is mapped as a constant label
null_lab  <- "Gene-wise Permuted"
hist_cols <- c(ds_cols[c("IM151", "JR101", "TCGA")], setNames("black", null_lab))

# y is density, not count: the null has 30x as many values as the observed
# data. Both layers share binwidth / boundary so bars line up.
g_hist_ctp <- ggplot(dens_long, aes(x = Value, y = after_stat(density))) +
  geom_histogram(data = null_long, aes(color = null_lab, fill = null_lab),
                 binwidth = 0.5, boundary = 0, alpha = 0.25, linewidth = 0.2) +
  geom_histogram(aes(color = dataset, fill = dataset), binwidth = 0.5, boundary = 0,
                 alpha = 0.4, linewidth = 0.2) +
  facet_grid(CTP ~ dataset) +
  coord_cartesian(xlim = c(-15, 10)) +
  scale_color_manual(values = hist_cols, breaks = names(hist_cols)) +
  scale_fill_manual( values = hist_cols, breaks = names(hist_cols)) +
  labs(x = "CTPscore (z)", y = "Density", color = "Dataset", fill = "Dataset") +
  theme_minimal(base_size = 8) +
  theme(axis.text       = element_text(size = 8, color = "black"),
        axis.text.x     = element_text(angle = 45, hjust = 1),
        strip.text      = element_text(size = 8),
        legend.text     = element_text(size = 8),
        panel.grid      = element_blank(),
        legend.position = "bottom",
        legend.key.size = unit(3, "mm"),
        legend.margin   = margin(0, 0, 0, 0))

ggsave(here(output.path, "CTP_distribution_R1_MPProlif_histograms.pdf"),
       plot = g_hist_ctp, width = 5, height = 2.8, device = cairo_pdf, family = "Arial")


# Panel B — combined CTP z-score + utilization heatmap ####
clust <- heatmap_cluster(zsc)

ds_anno_cols <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
ha <- HeatmapAnnotation(Dataset = meta$dataset,
                        col = list(Dataset = ds_anno_cols),
                        show_annotation_name = FALSE,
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
print(round(100 * sort(frac_on, decreasing = TRUE), 1))

frac_anno <- rowAnnotation(
  "% CTP Util" = anno_barplot(
    frac_on, gp = gpar(fill = "red"), border = FALSE,
    width = unit(1.2, "cm"),
    axis_param = list(side = "bottom",
                      at = c(0, 0.5, 1),
                      labels = c("0", "0.5", "1"), labels_rot = 0,
                      gp = gpar(fontsize = 8))),
  annotation_name_gp = gpar(fontsize = 8)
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

cairo_pdf(here(output.path, "Combined_CTPUtil_Score.pdf"), width = 4, height = 3, family = "Arial")
draw(combined,
     annotation_legend_list = list(ctp.legend, util.legend, ds.legend),
     annotation_legend_side = "bottom")
dev.off()
g.B <- grid.grabExpr(draw(combined, annotation_legend_list = list(ctp.legend, util.legend, ds.legend),
                          annotation_legend_side = "bottom", padding = unit(c(2, 2, 2, 8), "mm")), width = 4.9, height = 3.4)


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
  theme(axis.text   = element_text(size = 8, color = "black"),
        axis.title  = element_text(face = "bold"),
        plot.margin = margin(10, 10, 10, 10))

ggsave(plot = g_hist, filename = "CTP_utilization_per_sample_histogram.pdf",
       path = output.path, width = 2, height = 2, device = cairo_pdf, family = "Arial")
ggsave(plot = g_hist, filename = "CTP_utilization_per_sample_histogram.png",
       path = output.path, width = 2, height = 2, dpi = 600)
saveRDS(list(A = ggplotGrob(g_hist_ctp), B = g.B, C = ggplotGrob(g_hist)), here(output.path, "FigS2_panels.rds"))

sessionInfo()

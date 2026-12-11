#' ---
#' title: Figure S7 — R1-R4 OFF cohort characterization (utilization + CTPmax)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Restrict the unified bulk cohort to tumors that do NOT utilize any of
#' R1-R4 (the complement of the cohort entering 3.08_compute_ctp_pseudotime).
#'
#' Panel A: Combined CTPscore z-score heatmap + binary utilization heatmap
#'          across all 17 CTPs, Top annotation: dataset; right annotation: per-CTP
#'          % utilization.
#' Panel B: Per-sample CTPmax distribution as a percent-of-cohort bar plot,
#'          with bracket annotations summarising R5/R6, TME, Benign (B), and
#'          MP-Trans/Unch/Cilia/Ychr (MP) groupings.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(ComplexHeatmap)
library(circlize)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/figS7_R1R4_offcohort_CTPmax.R")
output.path <- here("output/figS7/figS7_R1R4_offcohort_CTPmax")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

pt_to_mm <- 8 / .pt


# Inputs ####
ctp.util   <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
ctp.zscore <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
se         <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))

rownames(ctp.util)   <- sub("_util$", "", rownames(ctp.util))
rownames(ctp.zscore) <- sub("_util$", "", rownames(ctp.zscore))

## Tumor samples that do NOT utilize any of R1-R4
tumor.samples <- colnames(se)[se$type == "Tumor"]
r1r4.util.sum <- colSums(ctp.util[c("R1", "R2", "R3", "R4"), tumor.samples,
                                   drop = FALSE])
samples       <- names(r1r4.util.sum)[r1r4.util.sum == 0]
cat("Total tumor samples:", length(tumor.samples), "\n")
cat("R1-R4 OFF cohort:", length(samples), "\n")

util.mat   <- ctp.util[, samples, drop = FALSE]
zscore.mat <- ctp.zscore[rownames(util.mat), samples, drop = FALSE]


# Row ordering: R1-R6, MP-Prolif, TME-*, B-*, then MP-Trans/Unch/Cilia/Ychr ####
ctp.order <- c(
  paste0("R", 1:6),
  "MP-Prolif",
  "TME-Tcell", "TME-Myelo", "TME-Endo", "TME-Stroma",
  "B-Epi", "B-RenEpi",
  "MP-Trans", "MP-Unch", "MP-Cilia", "MP-Ychr"
)
ctp.order  <- intersect(ctp.order, rownames(util.mat))
util.mat   <- util.mat[ctp.order, ]
zscore.mat <- zscore.mat[ctp.order, ]


# CTPmax: argmax of z-score among utilized CTPs; "None" if no CTP utilized ####
ctpmax <- vapply(colnames(util.mat), function(s) {
  u <- util.mat[, s]
  if (sum(u) == 0) return("None")
  cands <- names(u)[u == 1]
  cands[which.max(zscore.mat[cands, s])]
}, character(1))

ctpmax.df <- tibble(sampleID = colnames(util.mat), CTPmax = ctpmax)

write_tsv(ctpmax.df, here(output.path, "figS7_CTPmax_per_sample.tsv"))

ctpmax.tab <- ctpmax.df %>%
  dplyr::count(CTPmax) %>%
  mutate(pct = n / sum(n) * 100) %>%
  arrange(desc(n))

write_tsv(ctpmax.tab, here(output.path, "figS7_CTPmax_distribution.tsv"))


# Panel A — Combined CTPscore + utilization heatmap (Fig S2B style) ####
meta.sub <- as.data.frame(colData(se))[colnames(util.mat), ]

clust <- heatmap_cluster(zscore.mat)

ds_anno_cols <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
af  <- gpar(fontsize = 8, fontfamily = "Arial")
afb <- gpar(fontsize = 8, fontfamily = "Arial", fontface = "bold")
ha <- HeatmapAnnotation(Dataset = meta.sub$dataset,
                        col = list(Dataset = ds_anno_cols),
                        show_legend = FALSE,
                        annotation_name_gp = af, annotation_name_side = "left",
                        simple_anno_size = unit(2.5, "mm"))
ha2 <- HeatmapAnnotation(Dataset = meta.sub$dataset,
                         col = list(Dataset = ds_anno_cols),
                         show_legend = FALSE, show_annotation_name = FALSE,
                         simple_anno_size = unit(2.5, "mm"))

col_util <- c("1" = "#CB181D", "0" = "grey90")
zsc.col  <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))

frac_on   <- 100 * rowMeans(util.mat, na.rm = TRUE)
frac_on[c("R1", "R2", "R3", "R4")] <- NA
frac_anno <- rowAnnotation(
  "% utilizing" = anno_barplot(
    frac_on, gp = gpar(fill = "#CB181D", col = NA), border = FALSE,
    width = unit(1.4, "cm"), ylim = c(0, 100),
    axis_param = list(side = "bottom", at = c(0, 50, 100), gp = af, labels_rot = 0)),
  annotation_name_gp = af, annotation_name_side = "bottom", annotation_name_rot = 0
)

h_zsc <- Heatmap(
  zscore.mat, name = "CTPscore",
  col                 = zsc.col,
  top_annotation      = ha,
  cluster_columns     = clust$col_dend,
  show_heatmap_legend = FALSE,
  show_column_names   = FALSE,
  show_column_dend    = FALSE,
  cluster_rows        = FALSE,
  row_names_side      = "left",
  row_order           = ctp.order,
  row_names_gp        = af,
  column_title        = "CTPscore",
  column_title_gp     = afb,
  use_raster          = TRUE,
  raster_quality      = 5
)

h_util <- Heatmap(
  matrix(as.character(util.mat), nrow(util.mat), dimnames = dimnames(util.mat)),
  name                = "CTP Utilization",
  col                 = col_util,
  cluster_columns     = clust$col_dend,
  show_heatmap_legend = FALSE,
  top_annotation      = ha2,
  right_annotation    = frac_anno,
  cluster_rows        = FALSE,
  show_column_names   = FALSE,
  show_row_names      = FALSE,
  show_column_dend    = FALSE,
  column_title        = "CTP utilization",
  column_title_gp     = afb,
  row_order           = ctp.order,
  use_raster          = TRUE,
  raster_quality      = 5
)

zsc.legend  <- Legend(col_fun = zsc.col, title = "CTPscore", at = c(-4, 0, 4),
                      direction = "horizontal", legend_width = unit(2, "cm"),
                      title_gp = afb, labels_gp = af)
util.legend <- Legend(labels = c("Significant", "Not significant"), title = "CTP utilization",
                      legend_gp = gpar(fill = col_util[c("1", "0")]),
                      border = "grey40",
                      grid_height = unit(2.5, "mm"), grid_width = unit(2.5, "mm"),
                      title_gp = afb, labels_gp = af, nrow = 1)
ds.legend   <- Legend(labels = c("IM151", "JR101", "TCGA"), title = "Dataset",
                      legend_gp = gpar(fill = ds_anno_cols),
                      grid_height = unit(2.5, "mm"), grid_width = unit(2.5, "mm"),
                      title_gp = afb, labels_gp = af, nrow = 1)

combined <- h_zsc + h_util

gA <- grid.grabExpr(draw(combined, ht_gap = unit(2, "mm"), column_title_gp = afb,
                         column_title = sprintf("R1-R4 non-utilizing tumors (%d/%d)", length(samples), length(tumor.samples)),
                         annotation_legend_list = list(zsc.legend, util.legend, ds.legend),
                         annotation_legend_side = "bottom", legend_gap = unit(6, "mm")),
                    width = 7.2, height = 3.6)
saveRDS(gA, here(output.path, "FigS7A_panel.rds"))


# Panel B — CTPmax distribution barplot with grouping brackets ####
ctpmax.levels <- c(ctp.order, "None")
n.cohort      <- nrow(ctpmax.df)
class.cols    <- c(R = "#6A3D9A", TME = "#009E73", B = "#E69F00", MP = "gray50", None = "grey85")

bar.df <- ctpmax.df %>%
  dplyr::count(CTPmax) %>%
  mutate(CTPmax = factor(CTPmax, levels = ctpmax.levels),
         pct    = n / n.cohort * 100,
         class  = if_else(CTPmax == "None", "None", str_extract(as.character(CTPmax), "^[A-Z]+"))) %>%
  arrange(CTPmax) %>%
  mutate(CTPmax = fct_drop(CTPmax))

## Group annotations (R5/R6, TME, Benign B, MP-Trans/Unch/Cilia/Ychr)
group.defs <- list(
  list(label = "R5/R6", members = c("R5", "R6")),
  list(label = "TME",   members = c("TME-Tcell", "TME-Myelo", "TME-Endo", "TME-Stroma")),
  list(label = "B",     members = c("B-Epi", "B-RenEpi")),
  list(label = "MP",    members = c("MP-Trans", "MP-Unch", "MP-Cilia", "MP-Ychr"))
)

bracket.df <- map_dfr(group.defs, function(gd) {
  xs <- match(gd$members, levels(bar.df$CTPmax))
  tibble(label = gd$label,
         xmin  = min(xs) - 0.4,
         xmax  = max(xs) + 0.4,
         xmid  = mean(range(xs)),
         n_sum = bar.df %>% filter(CTPmax %in% gd$members) %>% pull(n)   %>% sum(),
         pct_sum = bar.df %>% filter(CTPmax %in% gd$members) %>% pull(pct) %>% sum())
})

y_top     <- max(bar.df$pct, na.rm = TRUE)
bracket_y <- y_top * 1.16
label_y   <- y_top * 1.22

g <- ggplot(bar.df, aes(x = CTPmax, y = pct, fill = class)) +
  geom_col(width = 0.8) +
  geom_text(aes(label = n), vjust = -0.3, size = pt_to_mm, family = "Arial") +
  geom_segment(data = bracket.df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmax), y = bracket_y, yend = bracket_y,
               linewidth = 0.3, color = "black") +
  geom_segment(data = bracket.df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmin),
               y = bracket_y, yend = bracket_y - y_top * 0.03,
               linewidth = 0.3, color = "black") +
  geom_segment(data = bracket.df, inherit.aes = FALSE,
               aes(x = xmax, xend = xmax),
               y = bracket_y, yend = bracket_y - y_top * 0.03,
               linewidth = 0.3, color = "black") +
  geom_text(data = filter(bar.df, CTPmax %in% c("MP-Prolif", "None")), inherit.aes = FALSE,
            aes(x = CTPmax, label = paste0(round(pct, 1), "%")),
            y = label_y, size = pt_to_mm, vjust = 0, family = "Arial") +
  geom_text(data = bracket.df, inherit.aes = FALSE,
            aes(x = xmid,
                label = paste0(label, ": ", n_sum,
                               " (", round(pct_sum, 1), "%)")),
            y = label_y, size = pt_to_mm, vjust = 0, family = "Arial") +
  scale_fill_manual(values = class.cols, guide = "none") +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, 0.05)),
                     limits = c(0, label_y * 1.12)) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8, color = "black"),
    axis.text.y      = element_text(size = 8, color = "black"),
    axis.title       = element_text(size = 8),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin      = margin(4, 4, 2, 4),
    text             = element_text(family = "Arial", size = 8)
  ) +
  labs(x = "Highest-scoring utilized CTP", y = paste0("% of tumors (n = ", n.cohort, ")"))

write_tsv(bracket.df, here(output.path, "figS7_CTPmax_group_summary.tsv"))

saveRDS(g, here(output.path, "FigS7B_panel.rds"))


sessionInfo()

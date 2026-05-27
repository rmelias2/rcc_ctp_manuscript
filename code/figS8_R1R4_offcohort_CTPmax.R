#' ---
#' title: Figure S8 — R1-R4 OFF cohort characterization (utilization + CTPmax)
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
#'
#' Formalized from code/scratch/util_heatmap_and_CTPmax_R1R4cohort.R.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(ComplexHeatmap)
library(circlize)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/figS8_R1R4_offcohort_CTPmax.R")
output.path <- here("output/figS8_R1R4_offcohort_CTPmax")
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


# CTPmax: argmax of z-score among utilized CTPs; "NONE" if no CTP utilized ####
ctpmax <- vapply(colnames(util.mat), function(s) {
  u <- util.mat[, s]
  if (sum(u) == 0) return("NONE")
  cands <- names(u)[u == 1]
  cands[which.max(zscore.mat[cands, s])]
}, character(1))

ctpmax.df <- tibble(sampleID = colnames(util.mat), CTPmax = ctpmax)

write_tsv(ctpmax.df, here(output.path, "figS8_CTPmax_per_sample.tsv"))

ctpmax.tab <- ctpmax.df %>%
  dplyr::count(CTPmax) %>%
  mutate(pct = n / sum(n) * 100) %>%
  arrange(desc(n))

write_tsv(ctpmax.tab, here(output.path, "figS8_CTPmax_distribution.tsv"))


# Panel A — Combined CTPscore + utilization heatmap (Fig S2B style) ####
meta.sub <- as.data.frame(colData(se))[colnames(util.mat), ]

clust <- heatmap_cluster(zscore.mat)

ds_anno_cols <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
ha <- HeatmapAnnotation(Dataset = meta.sub$dataset,
                        col = list(Dataset = ds_anno_cols),
                        show_legend = FALSE)

col_util <- colorRamp2(c(0, 1), c("gray", "red"))
zsc.col  <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))

frac_on   <- rowMeans(util.mat, na.rm = TRUE)
frac_anno <- rowAnnotation(
  "% CTP Util" = anno_barplot(
    frac_on, gp = gpar(fill = "red"), border = FALSE,
    width = unit(1.2, "cm"),
    axis_param = list(side = "bottom",
                      at = c(0, 0.25, 0.5, 0.75, 1),
                      labels = c("0", "0.25", "0.5", "0.75", "1"),
                      gp = gpar(fontsize = 6)))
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
  row_names_gp        = gpar(fontsize = 8),
  raster_quality      = 10
)

h_util <- Heatmap(
  util.mat, name = "CTP Utilization",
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

zsc.legend  <- Legend(col_fun = zsc.col, title = "CTPscore",
                      direction = "horizontal", grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8))
util.legend <- Legend(labels = c("Sig", "N.S."), title = "CTP Util",
                      direction = "horizontal",
                      legend_gp = gpar(fill = c(Sig = "red", "N.S." = "gray")),
                      border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                      ncol = 1)
ds.legend   <- Legend(labels = c("IM151", "JR101", "TCGA"), title = "Dataset",
                      direction = "horizontal",
                      legend_gp = gpar(fill = ds_anno_cols), border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                      ncol = 1)

combined <- h_zsc + h_util

pdf(here(output.path, "figS8A_Combined_CTPscore_Util_R1R4off.pdf"),
    width = 6.5, height = 3)
draw(combined,
     annotation_legend_list = list(zsc.legend, util.legend, ds.legend),
     annotation_legend_side = "bottom")
dev.off()


# Panel B — CTPmax distribution barplot with grouping brackets ####
ctpmax.levels <- c(ctp.order, "NONE")
n.cohort      <- nrow(ctpmax.df)

bar.df <- ctpmax.df %>%
  dplyr::count(CTPmax) %>%
  mutate(CTPmax = factor(CTPmax, levels = ctpmax.levels),
         pct    = n / n.cohort * 100) %>%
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
bracket_y <- y_top * 1.18
label_y   <- y_top * 1.30

g <- ggplot(bar.df, aes(x = CTPmax, y = pct)) +
  geom_col(fill = "steelblue", color = "black", linewidth = 0.2) +
  geom_text(aes(label = n), vjust = -0.3, size = pt_to_mm) +
  geom_segment(data = bracket.df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmax, y = bracket_y, yend = bracket_y),
               linewidth = 0.4, color = "black") +
  geom_segment(data = bracket.df, inherit.aes = FALSE,
               aes(x = xmin, xend = xmin,
                   y = bracket_y, yend = bracket_y - y_top * 0.03),
               linewidth = 0.4, color = "black") +
  geom_segment(data = bracket.df, inherit.aes = FALSE,
               aes(x = xmax, xend = xmax,
                   y = bracket_y, yend = bracket_y - y_top * 0.03),
               linewidth = 0.4, color = "black") +
  geom_text(data = bracket.df, inherit.aes = FALSE,
            aes(x = xmid, y = label_y,
                label = paste0(label, "\n", n_sum,
                               " (", round(pct_sum, 1), "%)")),
            size = pt_to_mm, lineheight = 0.85, fontface = "bold") +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, 0.05)),
                     limits = c(0, label_y * 1.05)) +
  theme_classic(base_size = 8) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 8, color = "black"),
    axis.text.y      = element_text(size = 8, color = "black"),
    axis.title       = element_text(size = 8),
    panel.grid       = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin      = margin(2, 2, 2, 2),
    text             = element_text(family = "sans", size = 8)
  ) +
  labs(x = NULL, y = "% of R1-R4 OFF cohort")

write_tsv(bracket.df, here(output.path, "figS8_CTPmax_group_summary.tsv"))

ggsave(here(output.path, "figS8B_CTPmax_distribution_barplot.pdf"),
       g, width = 3.3, height = 2.2)


sessionInfo()

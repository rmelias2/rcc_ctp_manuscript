#' ---
#' title: Figure 2D/E — PDX (Tumorgraft) CTP z-score heatmap + ccRCC vs nccRCC boxplot
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel D: ComplexHeatmap of CTP z-scores in the UTSW Tumorgraft cohort,
#' columns split by histological subtype (ccRCC / tRCC / pRCC / uRCC /
#' FHdRCC), rows ordered by fraction-utilized (one-sided p < 0.05).
#' Panel E: per-CTP boxplot (R1-R6) of z-scores, ccRCC vs nccRCC, points
#' colored by per-sample CTP utilization, Wilcoxon p stars.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)
library(matrixStats)
library(gtools)

here::i_am("code/fig2_PDX.R")
output.path <- here("output/fig2_PDX")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se      <- readRDS(here("output/1.07_dataprep_pdx_utsw_tg/tg_se.rds"))
zscores <- readRDS(here("output/3.02_score_ctps_pdx/pdx_zscores.rds"))

tg.meta <- as.data.frame(colData(se)) %>%
  mutate(Subtype = if_else(Subtype == "FH Deficient RCC", "FHdRCC", Subtype))

zscores <- zscores[, tg.meta$sampleID]


# Canonical CTP order ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Ychr", "MP-Cilia", "MP-Trans", "MP-Unch",
               "TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma",
               "B-RenEpi", "B-Epi")
ctp.order <- intersect(ctp.order, rownames(zscores))


# Panel D — heatmap ####
alpha   <- 0.05
pvals   <- 1 - pnorm(zscores)
sig_on  <- (zscores > 0) & (pvals < alpha)
frac_on <- rowMeans(sig_on, na.rm = TRUE)

frac_anno <- rowAnnotation(
  "% CTP Util" = anno_barplot(
    frac_on, gp = gpar(fill = "red"), border = FALSE,
    width = unit(1.2, "cm"),
    axis_param = list(side = "bottom",
                      at = c(0, 0.25, 0.5, 0.75, 1),
                      labels = c("0", "0.25", "0.5", "0.75", "1"),
                      gp = gpar(fontsize = 6)))
)

col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))

ha <- HeatmapAnnotation(
  Subtype = tg.meta$Subtype,
  Grade   = as.character(tg.meta$Grade),
  col = list(
    Subtype = c("ccRCC" = "lightblue", "tRCC" = "darkblue",
                "pRCC"  = "#ED90A4",   "uRCC" = "#ABB150",
                "FHdRCC" = "black"),
    Grade   = c("4" = "red", "3" = "orange", "2" = "darkgreen", "1" = "darkblue")),
  na_col = "grey85"
)

row_order <- order(rowMeans(sig_on), decreasing = TRUE)

h <- Heatmap(
  zscores[ctp.order, ],
  name                = "CTPscore",
  col                 = col_fun,
  na_col              = "grey95",
  show_heatmap_legend = TRUE,
  top_annotation      = ha,
  right_annotation    = frac_anno,
  cluster_rows        = FALSE,
  show_column_names   = FALSE,
  row_names_side      = "left",
  column_split        = factor(tg.meta$Subtype,
                               levels = c("ccRCC", "tRCC", "pRCC", "uRCC", "FHdRCC")),
  show_column_dend    = FALSE,
  column_title_rot    = 30,
  row_names_gp        = gpar(fontsize = 8),
  column_title_gp     = gpar(fontsize = 8)
)

pdf(here(output.path, "PDX_CTPzscore_heatmap.pdf"), width = 5, height = 3)
draw(h)
dev.off()


# Panel E — ccRCC vs nccRCC boxplot ####
ctp.scores.df <- as.data.frame(t(zscores))
ctp.scores.df$sampleID <- colnames(zscores)
ctp.scores.df <- left_join(ctp.scores.df, tg.meta, by = "sampleID")

ctps <- rownames(zscores)
df_long <- pivot_longer(ctp.scores.df, cols = any_of(ctps),
                        names_to = "CTP", values_to = "Value") %>%
  mutate(pval     = 1 - pnorm(Value),
         CTP_on   = Value > 0 & pval < 0.05,
         subtype2 = if_else(Subtype == "ccRCC", "ccRCC", "nccRCC"),
         CTP      = factor(CTP, levels = mixedsort(unique(CTP))))

ctps.of.interest <- c("R1", "R2", "R3", "R4", "R5", "R6")
plot_df <- df_long %>% filter(CTP %in% ctps.of.interest)

g <- ggplot(plot_df, aes(x = subtype2, y = Value)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               color = "black", fill = "white") +
  geom_jitter(aes(color = CTP_on), size = 0.4, width = 0.15, alpha = 0.6) +
  scale_color_manual(values = c("TRUE" = "#CB181D", "FALSE" = "grey70"),
                     labels = c("FALSE" = "n.s.", "TRUE" = "sig"),
                     name   = "CTP") +
  stat_compare_means(method = "wilcox.test",
                     label = "p.signif", size = 2.2, hide.ns = TRUE,
                     label.y = 0.8 * max(plot_df$Value, na.rm = TRUE)) +
  facet_wrap(~CTP, scales = "free_y", nrow = 1, strip.position = "top") +
  theme_bw(base_size = 8) +
  theme(panel.grid       = element_blank(),
        axis.title       = element_blank(),
        axis.text.x      = element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
        axis.text.y      = element_text(size = 7),
        strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold"),
        legend.position  = "right",
        legend.key.size  = unit(0.25, "cm"),
        legend.text      = element_text(size = 7),
        legend.title     = element_text(size = 7, face = "bold"),
        panel.spacing    = unit(0.3, "lines"),
        plot.margin      = margin(2, 2, 2, 2, "mm")) +
  coord_cartesian(clip = "off")

ggsave(here(output.path, "TG_CTPscore_vs_Subtype_boxplot.pdf"),
       plot = g, width = 4, height = 1.5, dpi = 450)

sessionInfo()

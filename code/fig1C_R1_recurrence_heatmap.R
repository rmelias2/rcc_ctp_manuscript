#' ---
#' title: Figure 1C — R1 marker-gene expression by dataset
#' author: Roy Elias
#' date: 2026-10-30
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Top 100 R1 genes (rC3TP::ctp_weights, weight order) x tumors, split by
#' dataset and sorted by decreasing R1 CTPscore; expression z-scaled per
#' cohort as in fig1B. Panel is assembled in fig1.R.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)

here::i_am("code/fig1C_R1_recurrence_heatmap.R")
output.path <- here("output/fig1/fig1C_R1_recurrence_heatmap")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
zscore <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
util   <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))

w  <- rC3TP::ctp_weights$R1
wt <- setNames(w[, 1], rownames(w))
genes <- names(wt)[1:100]
stopifnot(!is.unsorted(rev(wt[genes])), all(genes %in% rownames(se)))


# Order samples ####
tumor.se <- se[, se$type == "Tumor"]
cohorts  <- c("TCGA", "IM151", "JR101")
ord <- tibble(sampleID = colnames(tumor.se), cohort = tumor.se$cohort, R1 = zscore["R1", colnames(tumor.se)],
              util = util["R1_util", colnames(tumor.se)] == 1) %>%
  mutate(cohort = factor(cohort, levels = cohorts)) %>%
  arrange(cohort, desc(R1))
print(dplyr::count(ord, cohort, util))

x   <- assays(tumor.se)[[1]][genes, ]
mat <- do.call(cbind, lapply(cohorts, function(co) t(scale(t(x[, tumor.se$cohort == co])))))[, ord$sampleID]

## Agreement: per-gene mean z in R1-utilizing tumors, correlated across datasets ##
gm <- sapply(cohorts, function(co) rowMeans(mat[, ord$sampleID[ord$cohort == co & ord$util], drop = FALSE]))
print(round(cor(gm), 2))
write_csv(as_tibble(cor(gm), rownames = "dataset"), here(output.path, "R1_gene_mean_cor_by_dataset.csv"))


# Heatmap ####
col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
hm.col  <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))

ha <- HeatmapAnnotation(R1 = ord$R1, Utilized = ifelse(ord$util, "Yes", "No"),
                        col = list(R1 = col_fun, Utilized = c(Yes = "#CB181D", No = "gray90")),
                        show_legend = FALSE, annotation_name_gp = gpar(fontsize = 8),
                        simple_anno_size = unit(0.28, "cm"), gap = unit(0.5, "mm"))
ra <- rowAnnotation(Weight = anno_barplot(wt[genes], border = FALSE, gp = gpar(fill = "gray40", col = NA), width = unit(0.6, "cm"),
                                          axis_param = list(at = c(0, 0.06), labels = c("0", "0.06"), labels_rot = 0,
                                                            gp = gpar(fontsize = 8))),
                    annotation_name_gp = gpar(fontsize = 8))
n.lab <- table(ord$cohort)
h <- Heatmap(mat, col = hm.col, top_annotation = ha, right_annotation = ra,
             cluster_rows = FALSE, cluster_columns = FALSE, show_row_names = FALSE, show_column_names = FALSE,
             column_split = ord$cohort, column_title = paste0(names(n.lab), " (n = ", n.lab, ")"),
             column_title_gp = gpar(fontsize = 8, fontface = "bold"), column_gap = unit(1, "mm"),
             row_title = "R1 genes", row_title_gp = gpar(fontsize = 8),
             border = "black", use_raster = TRUE, raster_quality = 3, show_heatmap_legend = FALSE)

lg <- function(...) Legend(..., title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                           grid_width = unit(2.5, "mm"), grid_height = unit(2.5, "mm"))
legs <- packLegend(lg(col_fun = col_fun, title = "CTPscore", direction = "horizontal", legend_width = unit(1, "cm")),
                   lg(labels = c("Yes", "No"), legend_gp = gpar(fill = c("#CB181D", "gray90")), title = "R1 utilized", nrow = 1),
                   lg(col_fun = hm.col, title = "Norm. Exp.", direction = "horizontal", legend_width = unit(1, "cm")),
                   direction = "vertical", row_gap = unit(3, "mm"))

pC <- grid.grabExpr(draw(h), width = 18.6 / 2.54, height = 4.8 / 2.54)
saveRDS(pC, here(output.path, "Fig1C_panel.rds"))

## Legend shared by Fig 1B and 1C ##
ds.cols <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
legs.BC <- packLegend(lg(col_fun = col_fun, title = "CTPscore", direction = "horizontal", legend_width = unit(2, "cm")),
                      lg(col_fun = hm.col, title = "Norm. Exp.", direction = "horizontal", legend_width = unit(2, "cm")),
                      lg(labels = names(ds.cols), legend_gp = gpar(fill = ds.cols), title = "Dataset", nrow = 1),
                      lg(labels = c("Yes", "No"), legend_gp = gpar(fill = c("#CB181D", "gray90")), title = "R1 utilized", nrow = 1),
                      direction = "horizontal", column_gap = unit(8, "mm"))
saveRDS(grid.grabExpr(draw(legs.BC), width = 18.6 / 2.54, height = 1.2 / 2.54), here(output.path, "Fig1BC_legend.rds"))

cairo_pdf(here(output.path, "R1_recurrence_heatmap.pdf"), width = 18.6 / 2.54, height = 4.8 / 2.54, family = "Arial")
draw(h, annotation_legend_list = legs, annotation_legend_side = "right")
dev.off()

sessionInfo()

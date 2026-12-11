#' ---
#' title: Figure S9 — RCC vs Normal-kidney epithelial expression heatmap + R1 / B-RenEpi violins (Li 2022 scRNA)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: Per-cell expression heatmap of top-100 marker genes for
#'          {B-RenEpi, R1}, columns = single cells from Li 2022 split by
#'          group (nPT, PT, RCC) and ordered by decreasing R1 z-score
#'          within each group. Top annotations: R1 + B-RenEpi z-score.
#' Panel B: Per-cell violin plots of R1 and B-RenEpi z-scores by group
#'          (nPT vs PT vs RCC), Wilcoxon p-values vs RCC.

library(tidyverse)
library(here)
library(circlize)
library(ComplexHeatmap)
library(Seurat)
library(readxl)
library(ggplot2)
library(ggpubr)
library(ggforce)
library(patchwork)
library(ggrastr)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/figS9_R1_BRenEpi_RCCvsNormal.R")
output.path <- here("output/figS9/figS9_R1_BRenEpi_RCCvsNormal")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
meta <- readRDS(here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"))
meta$Barcode <- rownames(meta)
meta <- meta %>% mutate(consolidated_celltype = if_else(is.na(consolidated_celltype),
                                                        "Unk", consolidated_celltype))


# Subset to relevant broad types ####
meta_sub <- meta %>% filter(consolidated_celltype %in% c("RCC", "B-Epi"))


# Define groups: nPT / PT / RCC (B-RenEpi z >= 4 for normal calls) ####
meta_sub <- meta_sub %>%
  mutate(group = case_when(
    broad_type == "Epi_PT"     & `B-RenEpi` >= 4                          ~ "PT",
    broad_type == "Epi_non-PT" & `B-RenEpi` >= 4                          ~ "nPT",
    broad_type %in% c("Epi_PT", "Epi_non-PT") & `B-RenEpi` < 4            ~ "none",
    TRUE                                                                  ~ "RCC"
  )) %>%
  filter(group != "none") %>%
  arrange(factor(group, levels = c("nPT", "PT", "RCC")), desc(R1))

heatmap_col_order <- meta_sub$Barcode


# Marker genes for B-RenEpi + R1 (top 100 each, from rC3TP) ####
suppressPackageStartupMessages(library(rC3TP))

seurat_obj <- read_rds(here("output/1.08_dataprep_scrna_li2022/Li2022_Kidney.rds"))
mat <- GetAssayData(seurat_obj, assay = "SCT", layer = "data")

of.interest <- c("B-RenEpi", "R1")
genes_of_interest <- ctp_weights[of.interest] %>% map(~ rownames(.x)[1:100])
genes_flat <- unlist(genes_of_interest, use.names = FALSE)

df_genes <- data.frame(
  CTP  = rep(names(genes_of_interest), times = lengths(genes_of_interest)),
  gene = genes_flat,
  stringsAsFactors = FALSE
) %>% filter(gene %in% rownames(mat))

mat.sub <- mat[df_genes$gene, meta_sub$Barcode]


# Sparsity filter — drop genes detected in < 1% of these cells ####
pct_expressed <- rowMeans(mat.sub > 0)
keep_genes <- names(pct_expressed)[pct_expressed > 0.01]

mat.sub  <- mat.sub[keep_genes, ]
df_genes <- df_genes %>% filter(gene %in% keep_genes)
write_csv(df_genes, here(output.path, "r1_brenepi_genes.csv"))


# Panel A — heatmap ####
plot.mat <- t(scale(t(as.matrix(mat.sub))))
plot.mat <- plot.mat[rowSums(is.na(plot.mat)) == 0, ]
df_genes <- df_genes %>% filter(gene %in% rownames(plot.mat))

hm.col    <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
group_col <- c("PT" = "purple", "nPT" = "cyan", "RCC" = "brown")

ha <- HeatmapAnnotation(
  R1       = meta_sub$R1,
  B_RenEpi = meta_sub$`B-RenEpi`,
  col = list(R1       = colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow")),
             B_RenEpi = colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow")),
             Group    = group_col),
  annotation_label   = c("R1", "B-RenEpi"),
  show_legend        = c(FALSE, TRUE),
  annotation_legend_param = list(B_RenEpi = list(title = "CTPscore", title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8))),
  simple_anno_size   = unit(0.2, "cm"),
  annotation_name_gp = gpar(fontsize = 8))


# Curated gene labels
genes_in <- read_excel(here("data/curated/supfig_genes_to_annotate.xlsx"))
targets  <- genes_in %>% filter(!is.na(Annotate)) %>% pull(Annotate)
mark_at_left <- which(rownames(plot.mat) %in% targets)
left_genes_to_label <- rownames(plot.mat)[mark_at_left]
dups <- names(table(left_genes_to_label))[table(left_genes_to_label) > 1]
col_vec <- ifelse(left_genes_to_label %in% dups, "red", "black")

left_mark <- rowAnnotation(
  mark = anno_mark(at         = mark_at_left,
                   labels     = left_genes_to_label,
                   which      = "row",
                   side       = "left",
                   labels_gp  = gpar(fontsize = 8, col = col_vec),
                   link_width = unit(2, "mm")))


meta_sub$group <- factor(meta_sub$group, levels = c("nPT", "PT", "RCC"))
df_genes$CTP   <- factor(df_genes$CTP,   levels = c("B-RenEpi", "R1"))

h <- Heatmap(
  as.matrix(plot.mat),
  name              = "Norm. Exp.",
  col               = hm.col,
  top_annotation    = ha,
  left_annotation   = left_mark,
  column_split      = meta_sub$group,
  row_split         = df_genes$CTP,
  cluster_columns   = FALSE,
  column_order      = heatmap_col_order,
  cluster_rows      = TRUE,
  show_row_dend     = FALSE,
  show_column_names = FALSE,
  show_row_names    = FALSE,
  row_title_rot     = 0,
  row_title_gp      = gpar(fontsize = 8, fontface = "bold"),
  column_title_gp   = gpar(fontsize = 8, fontface = "bold"),
  heatmap_legend_param = list(title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8)),
  border            = TRUE,
  use_raster        = TRUE,
  raster_quality    = 5)

pdf(here(output.path, "RCC_vs_Normal_Heatmap.pdf"), width = 6, height = 2.5)
draw(h); dev.off()


# Panel B — R1 + B-RenEpi violins ####
my_colors <- c("nPT" = "cyan", "PT" = "purple", "RCC" = "brown")

pub_theme <- theme_classic(base_size = 8) +
  theme(legend.position = "none",
        axis.text.x = element_text(color = "black", face = "bold"),
        axis.text.y = element_text(color = "black"),
        plot.title  = element_text(hjust = 0.5, face = "bold"))

p1 <- ggplot(meta_sub, aes(x = group, y = R1, fill = group)) +
  geom_violin(scale = "width", trim = FALSE, alpha = 0.7,
              color = NA, quantile.linetype = 1) +
  rasterise(geom_sina(size = 0.1, alpha = 0.1, maxwidth = 0.5), dpi = 600) +
  scale_fill_manual(values = my_colors) +
  labs(title = "R1", y = "CTPscore", x = NULL) +
  pub_theme +
  stat_compare_means(comparisons = list(c("nPT", "RCC"), c("PT", "RCC")),
                     method = "wilcox.test", label = "p.signif", vjust = 0.5)

p2 <- ggplot(meta_sub, aes(x = group, y = `B-RenEpi`, fill = group)) +
  geom_violin(scale = "width", trim = FALSE, alpha = 0.7,
              color = NA, quantile.linetype = 1) +
  rasterise(geom_sina(size = 0.1, alpha = 0.1, maxwidth = 0.5), dpi = 600) +
  scale_fill_manual(values = my_colors) +
  labs(title = "B-RenEpi", y = "CTPscore", x = NULL) +
  pub_theme +
  stat_compare_means(comparisons = list(c("nPT", "RCC"), c("PT", "RCC")),
                     method = "wilcox.test", label = "p.signif", vjust = 0.5)

final_plot <- p1 + p2

pdf(here(output.path, "R1_vs_BRenEpi_ViolinPlots.pdf"), width = 3, height = 2)
print(final_plot); dev.off()

saveRDS(list(A = grid.grabExpr(draw(h), width = 4.63, height = 2.56), B = final_plot),
        here(output.path, "FigS9_panels.rds"))

sessionInfo()

#' ---
#' title: Figure 4 — CTP trajectory analysis 
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: DC1 vs DC2 scatter, faceted by CTP, points colored by CTP z-score.
#' Panel B: Trajectory gene-expression heatmap (top-100 marker genes per CTP
#'          for R1, R2, R4, R3, MP-Prolif), columns ordered by DPT1 and
#'          split by trajectory branch (BAP1-like vs PBRM1-like by R4>R2),
#'          with mutation-status, dataset, and pseudotime annotations.
#' Panel C: Pseudotime vs Fuhrman tumor grade in TCGA-KIRC (boxplot).
#' Panel D: TME score (Endo/Tcell/Myelo/Stroma) by max-CTP × trajectory.


library(SummarizedExperiment)
library(here)
library(tidyverse)
library(scales)
library(ComplexHeatmap)
library(circlize)
library(viridisLite)
library(readxl)
library(ggpubr)
library(patchwork)
library(gtools)

source(here("code/functions/heatmap_cluster.R"))

here::i_am("code/fig4_trajectory.R")
output.path <- here("output/fig4_trajectory")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL

mut.mat    <- read_rds(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
pseudotime <- read_csv(here("output/3.08_compute_ctp_pseudotime/pseudotime.csv"),
                       show_col_types = FALSE)
CTPscore   <- read_rds(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))


# Panel A — DC1 vs DC2 by CTP ####
ctps    <- c("R1", "R2", "R3", "R4", "MP_Prolif")
ctp_lab <- c(R1 = "R1", R2 = "R2", R3 = "R3", R4 = "R4",
             MP_Prolif = "MP-Prolif")

panel_ctp <- function(df, ctp) {
  ggplot(df %>% filter(CTP == ctp),
         aes(x = DC1, y = DC2, color = score)) +
    geom_point(size = 0.3) +
    scale_color_viridis_c(limits = c(-4, 4), oob = squish) +
    labs(title = ctp_lab[[ctp]], x = NULL, y = NULL, color = "CTPscore") +
    theme_classic(base_size = 7) +
    theme(plot.title  = element_text(face = "bold", hjust = 0.5, size = 8,
                                     margin = margin(b = 1)),
          axis.text   = element_text(color = "black", size = 7),
          plot.margin = margin(1, 1, 1, 1))
}

dm_long <- pseudotime %>%
  pivot_longer(cols = all_of(ctps), names_to = "CTP", values_to = "score") %>%
  mutate(CTP = factor(CTP, levels = ctps))

p_r1 <- panel_ctp(dm_long, "R1")
p_r2 <- panel_ctp(dm_long, "R2")
p_r4 <- panel_ctp(dm_long, "R4")
p_r3 <- panel_ctp(dm_long, "R3")
p_mp <- panel_ctp(dm_long, "MP_Prolif")

.no_leg <- function(p) p + theme(legend.position = "none")
row_r1  <- cowplot::plot_grid(NULL, .no_leg(p_r1), NULL,
                              ncol = 3, rel_widths = c(1, 2, 1))
row_mid <- cowplot::plot_grid(.no_leg(p_r2), .no_leg(p_r4),
                              ncol = 2, rel_widths = c(1, 1))
row_r3  <- cowplot::plot_grid(NULL, .no_leg(p_r3), NULL,
                              ncol = 3, rel_widths = c(1, 2, 1))
row_mp  <- cowplot::plot_grid(NULL, .no_leg(p_mp), NULL,
                              ncol = 3, rel_widths = c(1, 2, 1))

leg <- cowplot::get_legend(
  p_r1 + theme(legend.position = "bottom",
               legend.key.size = unit(3, "mm"),
               legend.title    = element_text(size = 8),
               legend.text     = element_text(size = 8)))

g_A <- cowplot::plot_grid(
  row_r1, row_mid, row_r3, row_mp, leg,
  ncol = 1, rel_heights = c(1, 1, 1, 1, 0.25))

ggsave(here(output.path, "dc1vsdc2_ccRCC_CTPs.pdf"),
       plot = g_A, width = 2.35, height = 3.8)


# Panel B — pseudotime heatmap of top marker genes ####
mut.df <- as.data.frame(t(mut.mat)) %>% rownames_to_column("sampleID")
ps     <- left_join(pseudotime, mut.df, by = "sampleID")

ps$trajectory <- if_else(ps$R2 > ps$R4, "PBRM1_like", "BAP1_like")

tumor.se   <- se[, ps$sampleID]
counts     <- assays(tumor.se)[["log2tpm"]]
meta_pse   <- as.data.frame(colData(tumor.se)) %>%
  left_join(dplyr::select(ps, sampleID, DPT1), by = "sampleID") %>%
  left_join(mut.df, by = "sampleID")

zscore.ctp.df <- as.data.frame(t(CTPscore))
zscore.ctp.df$sampleID <- colnames(CTPscore)
meta_pse <- left_join(meta_pse, zscore.ctp.df, by = "sampleID")

# Top-100 marker genes per CTP from rC3TP
suppressPackageStartupMessages(library(rC3TP))
of.interest <- c("R1", "R2", "R4", "R3", "MP-Prolif")
genes_of_interest <- ctp_weights[of.interest] %>% map(~ rownames(.x)[1:100])

df_genes <- data.frame(
  CTP  = rep(names(genes_of_interest), times = lengths(genes_of_interest)),
  gene = unlist(genes_of_interest, use.names = FALSE),
  stringsAsFactors = FALSE
) %>%
  filter(gene %in% rownames(counts))
df_genes$CTP <- factor(df_genes$CTP, levels = of.interest)
subset <- counts[df_genes$gene, ]

# Per-cohort z-scaling (preserves manuscript convention)
tcga.subset <- subset[, tumor.se[, tumor.se$cohort == "TCGA"]$sampleID]
im.subset   <- subset[, tumor.se[, tumor.se$cohort == "IM151"]$sampleID]
jr.subset   <- subset[, tumor.se[, tumor.se$cohort == "JR101"]$sampleID]
mat <- cbind(t(scale(t(tcga.subset))),
             t(scale(t(im.subset))),
             t(scale(t(jr.subset))))
mat <- mat[, colnames(counts)]


# Annotation tracks
col_fun        <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
hm.col         <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
brks           <- seq(0, 5, length.out = 100)
pseudotime.col <- colorRamp2(brks, viridis(length(brks)))

anno_list <- setNames(lapply(of.interest, function(ctp) meta_pse[[ctp]]), of.interest)
col_list  <- setNames(rep(list(col_fun), length(of.interest)), of.interest)

mut_genes   <- c("VHL", "BAP1", "KDM5C", "PBRM1", "TSC1", "PTEN", "CDKN2A")
all_mut_mat <- mut.mat[mut_genes, meta_pse$sampleID]
mut_anno    <- setNames(lapply(rownames(all_mut_mat), function(g) all_mut_mat[g, ]),
                        rownames(all_mut_mat))
mut_cols    <- setNames(rep(list(c("Alt" = "red", "Wt" = "lightgray")),
                            length(rownames(all_mut_mat))),
                        rownames(all_mut_mat))
anno_list   <- c(anno_list, mut_anno)
col_list    <- c(col_list, mut_cols)

dataset_rec <- recode(as.character(colData(se)[colnames(mat), "cohort"]),
                      IM151 = "IM", JR101 = "JR", TCGA = "TCGA")
anno_list$Dataset    <- dataset_rec
col_list$Dataset     <- c(IM = "red", JR = "blue", TCGA = "darkgreen")
anno_list$Pseudotime <- meta_pse$DPT1
col_list$Pseudotime  <- pseudotime.col

names(col_list)  <- str_replace(names(col_list),  "-", "_")
names(anno_list) <- str_replace(names(anno_list), "-", "_")

ha <- HeatmapAnnotation(df = anno_list, col = col_list, na_col = "white",
                        show_legend = FALSE,
                        annotation_name_gp = gpar(fontsize = 8),
                        simple_anno_size   = unit(0.2, "cm"))

# Curated gene labels
genes_in <- read_excel(here("data/curated/fig4_gene_to_annotate.xlsx"))
left_genes_to_label <- genes_in %>% filter(!is.na(Annotate)) %>% pull(Annotate)
mark_at_left <- which(rownames(mat) %in% left_genes_to_label)
left_genes_to_label <- rownames(mat)[mark_at_left]
dups <- names(table(left_genes_to_label))[table(left_genes_to_label) > 1]
col_vec <- ifelse(left_genes_to_label %in% dups, "red", "black")

left_mark <- rowAnnotation(
  mark = anno_mark(at = mark_at_left, labels = left_genes_to_label,
                   which = "row", side = "left",
                   labels_gp = gpar(fontsize = 9, col = col_vec)))

# Legends
ctp.legend       <- Legend(col_fun = col_fun,        title = "CTP z-score", grid_width = unit(2, "mm"),
                           title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 8))
heatmap.legend   <- Legend(col_fun = hm.col,         title = "Norm. Exp.",  grid_width = unit(2, "mm"),
                           title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 8))
dataset.legend   <- Legend(labels = c("JR", "IM", "TCGA"), title = "Dataset",
                           legend_gp = gpar(fill = c(IM = "red", JR = "blue", TCGA = "darkgreen")),
                           border = "black", grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                           title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 8), ncol = 1)
mut.legend       <- Legend(labels = c("Alt", "WT", "N/A"), title = "Alt Status",
                           legend_gp = gpar(fill = c(Alt = "red", WT = "lightgray", `N/A` = "white")),
                           border = "black", grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                           title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 8), ncol = 1)
psuedotime.legend <- Legend(col_fun = pseudotime.col, title = "Pseudotime", grid_width = unit(2, "mm"),
                            title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 8))

meta_pse$trajectory <- if_else(meta_pse$R2 > meta_pse$R4, "PBRM1 like", "BAP1 like")

h <- Heatmap(mat,
             show_heatmap_legend = FALSE,
             top_annotation      = ha,
             col                 = hm.col,
             show_column_names   = FALSE,
             name                = "Normalized Expression",
             column_order        = order(meta_pse$DPT1),
             column_split        = meta_pse$trajectory,
             column_gap          = unit(1, "mm"),
             show_row_names      = FALSE,
             show_row_dend       = FALSE,
             column_title_gp     = gpar(fontsize = 8),
             cluster_rows        = FALSE,
             left_annotation     = left_mark,
             row_title_side      = "right",
             row_title_gp        = gpar(fontsize = 8),
             row_title_rot       = 0,
             border              = "black",
             row_split           = df_genes$CTP,
             row_names_gp        = gpar(fontsize = 9),
             show_column_dend    = FALSE,
             raster_quality      = 3,
             cluster_columns     = FALSE,
             use_raster          = TRUE,
             column_title_rot    = 0)

pdf(here(output.path, "Trajectory_genes.pdf"), width = 6, height = 4)
draw(h, annotation_legend_list = list(ctp.legend, heatmap.legend, dataset.legend,
                                      mut.legend, psuedotime.legend))
dev.off()


# Panel C — TCGA-KIRC pseudotime by Fuhrman grade ####
tcga.meta <- read_tsv(here("output/1.01_dataprep_bulk_TCGA/TCGA.meta.tsv"),
                      show_col_types = FALSE)
ctp.df <- as.data.frame(t(CTPscore)) %>% rownames_to_column("sampleID")
ctp.df <- left_join(tcga.meta, ctp.df, by = "sampleID")
ctp.df <- ctp.df %>% mutate(NG = case_when(
  type == "Normal"               ~ "N",
  tumor_grade %in% c("G1", "G2") ~ "G1_2",
  tumor_grade %in% c("G3", "G4") ~ tumor_grade,
  .default = NA))
ctp.df$NG <- factor(ctp.df$NG, levels = c("N", "G1_2", "G3", "G4"))

plot_C <- ctp.df %>%
  left_join(dplyr::select(pseudotime, sampleID, DPT1), by = "sampleID") %>%
  filter(type == "Tumor", tumor_grade != "GX")

comps <- list(c("G1", "G2"), c("G2", "G3"), c("G3", "G4"))
grade_cols <- c(G1 = "#2E7D32", G2 = "#A5D6A7", G3 = "#FB8C00", G4 = "#C62828")

g_C <- ggplot(plot_C, aes(x = tumor_grade, y = DPT1, fill = tumor_grade)) +
  geom_boxplot(width = 0.8, alpha = 0.8, color = "darkgray", outlier.alpha = 0) +
  geom_jitter(width = 0.15, size = 0.3, alpha = 0.3, color = "gray40") +
  stat_summary(fun = median, geom = "point", size = 2, color = "black") +
  stat_summary(fun = median, geom = "line", aes(group = 1),
               color = "black", linewidth = 0.8, alpha = 0.9) +
  stat_compare_means(comparisons = comps, label = "p.signif", size = 3, vjust = 0.5) +
  scale_fill_manual(values = grade_cols) +
  theme_bw(base_size = 10) +
  labs(y = "Pseudotime") +
  theme(panel.grid     = element_blank(),
        legend.position = "none",
        axis.title.x   = element_blank(),
        axis.text.x    = element_text(angle = 45, hjust = 1, face = "bold"),
        plot.title     = element_text(size = 10, face = "bold", hjust = 0.5))

ggsave(here(output.path, "Pseudotime_vs_Fuhrman_Grade_violin_TCGA_KIRC.pdf"),
       plot = g_C, width = 3, height = 3, dpi = 600)


# Panel D — TME score boxplots by max-CTP × trajectory ####

ctp.df2 <- as.data.frame(t(CTPscore)) %>% rownames_to_column("sampleID")
plot_D  <- pseudotime %>%
  dplyr::select(sampleID, DC1, DC2, DC3, DPT1) %>%
  left_join(ctp.df2, by = "sampleID")

malig.epi <- c("R1", "R2", "R4", "R3", "MP-Prolif")
plot_D <- plot_D %>%
  rowwise() %>%
  mutate(max_ctp    = malig.epi[which.max(c_across(all_of(malig.epi)))],
         trajectory = if_else(R4 > R2, "BAP1-like", "PBRM1-like")) %>%
  ungroup() %>%
  mutate(max_ctp2 = if_else(max_ctp %in% c("R2", "R4"), "R2/R4", max_ctp))

tme <- c("TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma")

plot_long <- plot_D %>%
  dplyr::select(sampleID, max_ctp2, trajectory, all_of(tme)) %>%
  pivot_longer(cols = all_of(tme), names_to = "TME_Type", values_to = "Score")

plot_long$max_ctp2 <- factor(plot_long$max_ctp2, levels = c("R1", "R2/R4", "R3", "MP-Prolif"))
plot_long$TME_Type <- factor(plot_long$TME_Type, levels = tme)

trend_stats <- plot_long %>%
  group_by(TME_Type, trajectory) %>%
  summarise(cor_res = list(cor.test(as.numeric(max_ctp2), Score, method = "spearman")),
            .groups = "drop") %>%
  rowwise() %>%
  mutate(rho   = round(cor_res$estimate, 2),
         p.val = cor_res$p.value,
         stars = case_when(p.val < 0.001 ~ "***",
                           p.val < 0.01  ~ "**",
                           p.val < 0.05  ~ "*",
                           TRUE          ~ "ns"),
         label  = paste0("r=", rho, stars),
         base_y = case_when(TME_Type == "TME-Endo"   ~ 15,
                            TME_Type == "TME-Tcell"  ~ 18,
                            TME_Type == "TME-Myelo"  ~ 13,
                            TME_Type == "TME-Stroma" ~ 14),
         y_pos  = if_else(trajectory == "BAP1-like", base_y + 1.5, base_y))

bottom_stars <- list(cutpoints = c(0, 0.001, 0.01, 0.05, Inf),
                     symbols   = c("***", "**", "*", "ns"))

g_D <- ggplot(plot_long, aes(x = max_ctp2, y = Score, fill = trajectory)) +
  geom_boxplot(position = position_dodge(width = 0.8), outlier.shape = NA,
               alpha = 0.8, lwd = 0.4) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1, dodge.width = 0.8),
             size = 0.1, alpha = 0.2, color = "black") +
  stat_summary(fun = median, geom = "line",
               aes(group = trajectory, color = trajectory),
               position = position_dodge(width = 0.8),
               size = 1, alpha = 0.8) +
  stat_compare_means(aes(group = trajectory), label = "p.signif",
                     method = "wilcox.test", hide.ns = TRUE,
                     label.y = -11, symnum.args = bottom_stars) +
  geom_text(data = trend_stats,
            aes(x = 0.6, y = y_pos, label = label, color = trajectory),
            hjust = 0, size = 3.5, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ TME_Type, scales = "free_y", nrow = 1) +
  scale_fill_manual(values  = c("BAP1-like" = "#56B4E9", "PBRM1-like" = "#E69F00")) +
  scale_color_manual(values = c("BAP1-like" = "#2c7fb8", "PBRM1-like" = "#d95f02")) +
  theme_bw() +
  theme(legend.position    = "bottom",
        axis.text.x        = element_text(angle = 45, hjust = 1),
        strip.background   = element_rect(fill = "white"),
        panel.grid.major.x = element_blank()) +
  labs(y = "TME Score", x = "CTP Group")

ggsave(here(output.path, "Pseudotime_TME_boxplot_final.pdf"),
       plot = g_D, width = 5, height = 3)

sessionInfo()

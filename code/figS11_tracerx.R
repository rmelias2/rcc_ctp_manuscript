#' ---
#' title: Figure S11 — TRACERx Renal supplementary panels (HMs + TS associations)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: Early-only patient CTP heatmap
#' Panel B: Late-only patient CTP heatmap
#' Panel C: EtoL (mixed Early + Late) patient CTP heatmap
#' Panel D: TS vs N alterations violin (unpaired, multi-region samples)
#' Panel E: TS vs WGII violin (unpaired, multi-region samples)
#'
#' Direct port of code/12.2_tracerX_lesion_evolution.R; minimal edits
#' (paths only). Shares CTPmax / TS / Trajectory / CTP_stage logic with
#' fig5_DG_tracerx.R.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(ggpubr)
library(ComplexHeatmap)
library(circlize)

here::i_am("code/figS11_tracerx.R")
output.path <- here("output/figS11_tracerx")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se        <- read_rds(here("output/1.12_dataprep_bulk_TRACERx/tracerx_se.rds"))
CTPscores <- read_rds(here("output/3.06_score_ctps_tracerx/tracerx_zscores.rds"))
calls     <- read_rds(here("output/3.06_score_ctps_tracerx/tracerx_calls.rds"))

mut.data <- as.matrix(as.data.frame(colData(se)) %>% dplyr::select(VHL:loss_14q))
rownames(mut.data) <- colData(se)$sampleID
all_mut_mat <- matrix(
  ifelse(mut.data %in% c(1, 2, 3), "Alt",
         ifelse(mut.data == 0, "WT", as.character(mut.data))),
  nrow     = nrow(mut.data),
  ncol     = ncol(mut.data),
  dimnames = dimnames(mut.data))


# CTPmax / TS / Trajectory come from rC3TP::ctp_calls (stringent, alpha=0.05)
# computed in 3.06; merge with raw zscores for downstream filters. ####
ctp.scores.df <- as.data.frame(t(CTPscores)) %>% rownames_to_column("sampleID")

meta <- as.data.frame(colData(se)) %>%
  filter(type != "NORMAL") %>%                   # drop synthesized normal rows
  left_join(ctp.scores.df, by = "sampleID") %>%
  left_join(calls,         by = "sampleID") %>%
  # Relabel CTPmax == "other" samples as TS = "Unc" (Unclassified).
  mutate(TS = if_else(CTPmax == "other", "Unc", TS))

meta$TS         <- factor(meta$TS, levels = c("Early", "Intermediate", "Late", "Unc"))
meta$Trajectory <- factor(meta$Trajectory, levels = c("PBRM1-like", "BAP1-like"))
meta$CTPmax     <- factor(meta$CTPmax,
                          levels = c("R1", "R2", "R4", "R3", "MP-Prolif", "other"))

multi.regions <- meta %>%
  filter(Regions > 1) %>%
  mutate(all_alterations = as.numeric(all_alterations),
         CTP_stage = case_when(CTPmax %in% c("R1", "R4", "R2")    ~ "Early",
                               CTPmax %in% c("R3", "MP-Prolif")    ~ "Late",
                               TRUE                                ~ NA_character_))


# Panel D — TS vs N alterations (unpaired) ####
TS.col <- c("Early" = "darkgreen", "Intermediate" = "orange",
            "Int"   = "orange",     "Late"          = "red")
pair_TS <- list(c("Early", "Intermediate"), c("Intermediate", "Late"))

build_ts_violin <- function(df, ycol, ylab, out_pdf) {
  df_p <- df %>% filter(!is.na(TS), TS != "Unc") %>%
    mutate(TS = factor(TS, levels = c("Early", "Intermediate", "Late")))
  pair_x <- list(c("Early", "Intermediate"), c("Intermediate", "Late"))
  p <- ggplot(df_p, aes(x = TS, y = .data[[ycol]], fill = TS)) +
    geom_violin(trim = FALSE, alpha = 0.7, color = NA) +
    stat_compare_means(comparisons = pair_x,
                       label.x.npc = "left",
                       label = "p.signif", size = 4, hide.ns = TRUE) +
    geom_boxplot(width = 0.2, outlier.shape = NA, alpha = 0.9, color = "black") +
    geom_jitter(width = 0.15, size = 0.7, alpha = 0.5) +
    scale_fill_manual(values = TS.col, guide = "none") +
    labs(x = "Transcriptomic Stage", y = ylab) +
    theme_classic(base_size = 8) +
    theme(plot.title   = element_text(hjust = 0.5, face = "bold"),
          axis.text.x  = element_text(angle = 45, hjust = 1, vjust = 1),
          axis.text.y  = element_text(color = "black"),
          axis.title.y = element_text(face = "bold"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))
  ggsave(plot = p, filename = here(output.path, out_pdf),
         device = "pdf", width = 2, height = 2)
}

build_ts_violin(multi.regions, "all_alterations", "N alterations",
                "TRACERx_multi_region_TS_vs_all_alterations.pdf")
build_ts_violin(multi.regions, "wgii", "WGII",
                "TRACERx_multi_region_CTPmax_vs_WGII.pdf")


# EtoL stratification ####
pt_EtoL <- multi.regions %>%
  group_by(ptID) %>%
  summarise(has_early = any(CTP_stage == "Early", na.rm = TRUE),
            has_late  = any(CTP_stage == "Late",  na.rm = TRUE),
            EtoL      = case_when( has_early &  has_late ~ "EtoL",
                                   has_early & !has_late ~ "Early only",
                                  !has_early &  has_late ~ "Late only",
                                  TRUE                   ~ NA_character_),
            .groups = "drop")


# Heatmap helper (port from original) ####
plot_CTP_heatmap <- function(meta, CTPscores, mut_matrix, patients,
                             mut_genes = c("VHL", "PBRM1", "BAP1", "SETD2",
                                           "PTEN", "TSC1", "TP53", "loss_9p"),
                             CTPs_use = c("R1", "R2", "R4", "R3", "MP-Prolif"),
                             row_split_vec = NULL,
                             heat_col = colorRamp2(c(-4, 0, 4),
                                                   c("blue", "black", "yellow"))) {

  meta_sub  <- meta %>% filter(ptID %in% patients)
  if (nrow(meta_sub) == 0) stop("Check ptIDs, not in data")

  sampleIDs <- meta_sub$sampleID
  mat       <- CTPscores[CTPs_use, sampleIDs, drop = FALSE]
  mut_mat   <- t(mut_matrix)[mut_genes, sampleIDs, drop = FALSE]

  ts_cols   <- c("Early" = "darkgreen", "Intermediate" = "orange",
                 "Late"  = "red",       "Unc"          = "gray70")
  traj_cols <- c("PBRM1-like" = "brown", "BAP1-like" = "blue", "Unc" = "gray70")

  mut_anno <- setNames(lapply(rownames(mut_mat), function(g) mut_mat[g, ]),
                       rownames(mut_mat))
  mut_cols <- setNames(replicate(length(mut_genes),
                                 c("Alt" = "red", "WT" = "lightgray"), simplify = FALSE),
                       mut_genes)

  mut_anno <- c(mut_anno,
                list(WGII = as.numeric(meta_sub$wgii)))
  mut_cols <- c(mut_cols,
                list(WGII = colorRamp2(c(0, 1), c("white", "blue"))))

  ha <- HeatmapAnnotation(df = mut_anno, col = mut_cols, na_col = "white",
                          show_legend = FALSE,
                          annotation_name_gp = gpar(fontsize = 7),
                          simple_anno_size = unit(0.20, "cm"))

  traj_vec <- as.character(meta_sub$Trajectory)
  traj_vec[is.na(traj_vec)] <- "Unc"
  traj_vec <- factor(traj_vec, levels = c("PBRM1-like", "BAP1-like", "Unc"))

  ha_bot <- HeatmapAnnotation(
    df  = data.frame(TS = meta_sub$TS, Trajectory = traj_vec),
    col = list(TS = ts_cols, Trajectory = traj_cols),
    na_col = "white", show_legend = FALSE,
    annotation_name_gp = gpar(fontsize = 7),
    simple_anno_size   = unit(0.20, "cm"))

  Heatmap(mat, top_annotation = ha, bottom_annotation = ha_bot,
          name = "CTPscore", col = heat_col,
          cluster_rows = FALSE, show_heatmap_legend = FALSE,
          cluster_columns = TRUE, show_column_dend = FALSE,
          column_split = meta_sub$ptID,
          show_column_names = FALSE,
          column_title_rot = 45, column_title_gp = gpar(fontsize = 9),
          show_row_names = TRUE, row_split = row_split_vec,
          row_names_gp = gpar(fontsize = 8))
}


# Legends (shared across A/B/C) ####
col_fun  <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
wgii_co  <- colorRamp2(c(0, 1),     c("white", "blue"))

ctp.legend     <- Legend(col_fun = col_fun, title = "CTPscore",
                         grid_width = unit(2, "mm"),
                         title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6))
wgii.legend    <- Legend(col_fun = wgii_co, title = "WGII",
                         grid_width = unit(2, "mm"),
                         title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6))
mut.legend     <- Legend(labels = c("Alt", "WT", "N/A"), title = "Alt Status",
                         legend_gp = gpar(fill = c(Alt = "red", WT = "gray80", `N/A` = "white")),
                         border = "black",
                         grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                         title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                         ncol = 1)
ts.legend <- Legend(labels = c("Early", "Intermediate", "Late", "Unc"),
                    title = "Transcriptomic Stage",
                    legend_gp = gpar(fill = c("Early" = "darkgreen",
                                              "Intermediate" = "orange",
                                              "Late" = "red",
                                              "Unc"  = "gray70")),
                    border = "black",
                    grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                    title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                    ncol = 1)
traj.legend <- Legend(labels = c("PBRM1-like", "BAP1-like", "Unc"),
                      title = "Trajectory",
                      legend_gp = gpar(fill = c("PBRM1-like" = "brown",
                                                "BAP1-like"  = "blue",
                                                "Unc"        = "gray70")),
                      border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                      ncol = 1)


# Panels A/B/C — Early-only / Late-only / EtoL CTP heatmaps ####
draw_HM <- function(et_label, out_pdf) {
  patients_to_plot <- pt_EtoL %>% filter(EtoL == et_label) %>% pull(ptID)
  h <- plot_CTP_heatmap(
    meta       = meta,
    CTPscores  = CTPscores,
    mut_matrix = all_mut_mat,
    patients   = patients_to_plot,
    CTPs_use   = c("R1", "R2", "R4", "R3", "MP-Prolif"),
    row_split_vec = NULL)
  pdf(here(output.path, out_pdf), width = 8, height = 2.5)
  draw(h, annotation_legend_list = list(ctp.legend, mut.legend, wgii.legend,
                                        ts.legend, traj.legend))
  dev.off()
}

draw_HM("Early only", "Early_only_TRACERx_HM.pdf")
draw_HM("Late only",  "Late_only_TRACERx_HM.pdf")
draw_HM("EtoL",       "EtoL_TRACERx_HM.pdf")

sessionInfo()

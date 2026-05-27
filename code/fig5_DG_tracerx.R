#' ---
#' title: Figure 5D-G — TRACERx Renal multi-region trajectory + lesion-evolution panels
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel D: Per-alteration frequency stacked bar across the TS-Discordant
#'          subset of multi-region patients (Early/Int Private | Shared |
#'          Late Private), sorted by Late-Private count.
#' Panel E: Paired Wilcoxon — mean N alterations per patient,
#'          Early/Int-CTP vs Late-CTP regions (paired patients only).
#' Panel F: Same paired layout for mean WGII (whole-genome instability).
#' Panel G: Highlight CTP heatmap for cases K206 / K153 / K220 / K136
#'          showing CTPscores + per-sample mutation, WGII, TS, Trajectory.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(ggpubr)
library(ComplexHeatmap)
library(circlize)

set.seed(123)

here::i_am("code/fig5_DG_tracerx.R")
output.path <- here("output/fig5_DG_tracerx")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se        <- read_rds(here("output/1.12_dataprep_bulk_TRACERx/tracerx_se.rds"))
CTPscores <- read_rds(here("output/3.06_score_ctps_tracerx/tracerx_zscores.rds"))
calls     <- read_rds(here("output/3.06_score_ctps_tracerx/tracerx_calls.rds"))


# CTPmax / TS / Trajectory come from rC3TP::ctp_calls (stringent, alpha=0.05)
# computed in 3.06; merge calls + raw zscores into the per-sample meta. ####
ctp.scores.df <- as.data.frame(t(CTPscores)) %>% rownames_to_column("sampleID")

meta <- as.data.frame(colData(se)) %>%
  filter(type != "NORMAL") %>%                   # drop synthesized normal rows
  left_join(ctp.scores.df, by = "sampleID") %>%
  left_join(calls,         by = "sampleID") %>%
  # Relabel CTPmax == "other" samples as TS = "Unc" (Unclassified) — i.e.,
  # samples with no FDR-utilized R1-R4 / MP-Prolif CTP. 
  mutate(TS = if_else(CTPmax == "other", "Unc", TS))

meta$TS         <- factor(meta$TS, levels = c("Early", "Intermediate", "Late", "Unc"))
meta$Trajectory <- factor(meta$Trajectory, levels = c("PBRM1-like", "BAP1-like"))
meta$CTPmax     <- factor(meta$CTPmax,
                          levels = c("R1", "R2", "R4", "R3", "MP-Prolif", "other"))

multi.regions <- meta %>%
  filter(Regions > 1) %>%
  mutate(all_alterations = as.numeric(all_alterations),
         CTP_stage = case_when(CTPmax %in% c("R1", "R4", "R2")    ~ "Early/Int",
                               CTPmax %in% c("R3", "MP-Prolif")    ~ "Late",
                               TRUE                                ~ NA_character_))


# Multi-region patient classification (Early/Int only, Discordant, Late only) ####
pt_groups <- multi.regions %>%
  group_by(ptID) %>%
  summarise(has_EI   = any(CTP_stage == "Early/Int", na.rm = TRUE),
            has_Late = any(CTP_stage == "Late",      na.rm = TRUE),
            .groups = "drop") %>%
  mutate(group = case_when( has_EI &  has_Late ~ "Discordant",
                            has_EI & !has_Late ~ "Early/Int only",
                           !has_EI &  has_Late ~ "Late only",
                           TRUE                ~ "Unc only"))

cat("\n=== Fig 5 — multi-region patient classification ===\n")
cat("Total multi-region patients:", nrow(pt_groups), "\n")
print(as.data.frame(table(group = pt_groups$group)))


# Panels E + F — paired Early/Int vs Late ####
paired_df <- multi.regions %>%
  filter(CTP_stage %in% c("Early/Int", "Late")) %>%
  mutate(CTP_stage = factor(CTP_stage, levels = c("Early/Int", "Late"))) %>%
  group_by(ptID, CTP_stage) %>%
  summarise(mean_all_alt = mean(all_alterations, na.rm = TRUE),
            mean_wgii    = mean(wgii,            na.rm = TRUE),
            .groups = "drop") %>%
  group_by(ptID) %>%
  filter(n_distinct(CTP_stage) == 2) %>%
  ungroup()


# Print paired Wilcoxon p-values for the abstract / fig legend ####
.print_paired <- function(df, y_col, label) {
  d <- df %>% mutate(y = .data[[y_col]]) %>%
    filter(!is.na(y) & !is.nan(y))
  bad <- d %>% group_by(ptID) %>% filter(n_distinct(CTP_stage) < 2) %>% pull(ptID)
  d <- d %>% filter(!ptID %in% bad)
  w <- d %>% select(ptID, CTP_stage, y) %>%
    pivot_wider(names_from = CTP_stage, values_from = y)
  wt <- wilcox.test(w$"Early/Int", w$"Late", paired = TRUE)
  cat(sprintf("%-18s paired Wilcoxon (n=%d patients):  V = %.1f,  p = %s\n",
              label, nrow(w), wt$statistic, format.pval(wt$p.value, digits = 3)))
}
cat("\n=== Fig 5E/F paired analyses (Early/Int vs Late) ===\n")
.print_paired(paired_df, "mean_all_alt", "Panel E (N alt)")
.print_paired(paired_df, "mean_wgii",    "Panel F (WGII)")


paired_panel <- function(df, y_col, y_label, out_pdf) {
  miss   <- df %>% filter(is.na(.data[[y_col]])) %>% pull(ptID)
  plot_d <- df %>% filter(!ptID %in% miss)

  set.seed(123)
  pt_offsets <- plot_d %>%
    distinct(ptID) %>%
    mutate(x_jit = runif(n(), -0.07, 0.07))

  paired_jit    <- plot_d %>% left_join(pt_offsets, by = "ptID") %>%
    mutate(x_num = as.numeric(CTP_stage) + x_jit)
  paired_violin <- plot_d %>% mutate(x_num = as.numeric(CTP_stage))

  p <- ggplot(plot_d, aes(x = CTP_stage, y = .data[[y_col]])) +
    stat_compare_means(paired = TRUE, label.x.npc = "center", label = "p.signif") +
    geom_violin(data = paired_violin,
                aes(x = x_num, y = .data[[y_col]],
                    group = CTP_stage, fill = CTP_stage),
                trim = FALSE, alpha = 0.5, color = NA) +
    geom_boxplot(data = paired_violin,
                 aes(x = x_num, y = .data[[y_col]],
                     group = CTP_stage, fill = CTP_stage),
                 width = 0.2, outlier.shape = NA, alpha = 0.9, color = "black") +
    geom_line(data = paired_jit,
              aes(x = x_num, y = .data[[y_col]], group = ptID),
              alpha = 0.5, color = "gray60") +
    geom_point(data = paired_jit,
               aes(x = x_num, y = .data[[y_col]]),
               color = "black", size = 0.5) +
    scale_fill_manual(values = c("Early/Int" = "darkgreen", "Late" = "red"), guide = "none") +
    labs(x = "Stage", y = y_label, title = NULL) +
    theme_classic(base_size = 9) +
    theme(plot.title   = element_text(hjust = 0.5, face = "bold"),
          axis.text.x  = element_text(face = "bold"),
          axis.text.y  = element_text(color = "black"),
          axis.title.y = element_text(face = "bold"),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5))

  ggsave(plot = p, filename = here(output.path, out_pdf),
         device = "pdf", width = 1, height = 1.2)
}

paired_panel(paired_df, "mean_all_alt", "Mean Alterations",
             "TRACERx_multi_region_CTP_Early_vs_Late_all_alterations_paired.pdf")
paired_panel(paired_df, "mean_wgii",    "WGII",
             "TRACERx_multi_region_CTP_Early_vs_Late_WGII_paired.pdf")


# Panel D — Late-Private alteration frequency in TS-Discordant patients ####
pt_to_mm <- 8 / .pt

pt_stage <- multi.regions %>%
  group_by(ptID) %>%
  summarise(has_EI   = any(CTP_stage == "Early/Int", na.rm = TRUE),
            has_Late = any(CTP_stage == "Late",      na.rm = TRUE),
            .groups  = "drop") %>%
  mutate(ts_group = case_when( has_EI &  has_Late ~ "Discordant",
                               has_EI & !has_Late ~ "Early/Int only",
                              !has_EI &  has_Late ~ "Late only",
                              TRUE                ~ "Unc only"))

disc_pts <- pt_stage %>% filter(ts_group == "Discordant") %>% pull(ptID)

gene_cols <- c("VHL","PBRM1","SETD2","PIK3CA","MTOR","PTEN","KDM5C",
               "BAP1","TP53","TSC1","TSC2","ARID1A","TCEB1")
cnv_cols  <- c("gain_1q","gain_2q","gain_5q","gain_7q","gain_8q",
               "gain_12p","gain_20q","loss_1p","loss_3p","loss_4q",
               "loss_6q","loss_8p","loss_9p","loss_14q")
alt_cols  <- c(gene_cols, cnv_cols)

alt_mat <- multi.regions %>%
  dplyr::select(sampleID, ptID, CTP_stage, all_of(alt_cols)) %>%
  filter(ptID %in% disc_pts, CTP_stage %in% c("Early/Int", "Late")) %>%
  mutate(across(all_of(gene_cols), ~ as.integer(.x > 0)),
         across(all_of(cnv_cols),  ~ as.integer(.x > 0)))

classify_pair <- function(ei_vec, late_vec) {
  ei_alt   <- any(ei_vec   == 1, na.rm = TRUE)
  late_alt <- any(late_vec == 1, na.rm = TRUE)
  if      ( late_alt & !ei_alt) "Late Private"
  else if (!late_alt &  ei_alt) "Early/Int Private"
  else if ( late_alt &  ei_alt) "Shared"
  else                          "Absent"
}

per_pt_alt <- alt_mat %>%
  pivot_longer(all_of(alt_cols), names_to = "alt", values_to = "v") %>%
  group_by(ptID, alt, CTP_stage) %>%
  summarise(v = list(v), .groups = "drop") %>%
  pivot_wider(names_from = CTP_stage, values_from = v) %>%
  rowwise() %>%
  mutate(class = classify_pair(`Early/Int`, `Late`)) %>%
  ungroup() %>%
  dplyr::select(ptID, alt, class)

alt_freq <- per_pt_alt %>%
  group_by(alt) %>%
  summarise(n_late_priv  = sum(class == "Late Private"),
            n_early_priv = sum(class == "Early/Int Private"),
            n_shared     = sum(class == "Shared"),
            .groups = "drop") %>%
  filter((n_late_priv + n_early_priv + n_shared) > 0) %>%
  arrange(desc(n_late_priv))

alt_order <- alt_freq$alt

alt_freq_plot <- alt_freq %>%
  pivot_longer(c(n_late_priv, n_shared, n_early_priv),
               names_to = "class", values_to = "n") %>%
  mutate(class = recode(class,
                        n_late_priv  = "Late Private",
                        n_early_priv = "Early/Int Private",
                        n_shared     = "Shared"),
         class = factor(class,
                        levels = c("Early/Int Private", "Shared", "Late Private")),
         alt   = factor(alt, levels = rev(alt_order)))

p_D <- ggplot(alt_freq_plot, aes(x = n, y = alt, fill = class)) +
  geom_col(color = "black", linewidth = 0.2,
           position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c("Late Private"      = "red",
                               "Shared"            = "gray70",
                               "Early/Int Private" = "darkgreen"),
                    name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = paste0("N patients (of ", length(disc_pts), " TS-Discordant)"),
       y = NULL) +
  theme_classic(base_size = 8) +
  theme(axis.text       = element_text(size = 8, color = "black"),
        axis.title      = element_text(size = 8),
        legend.text     = element_text(size = 8),
        legend.title    = element_text(size = 8),
        legend.key.size = unit(3, "mm"),
        legend.position = "right",
        panel.grid      = element_blank(),
        plot.margin     = margin(2, 2, 2, 2),
        text            = element_text(family = "sans", size = 8))

ggsave(plot = p_D,
       filename = here(output.path, "TRACERx_late_private_alteration_frequency.pdf"),
       width = 3.5, height = 3.2)

write_tsv(alt_freq,
          here(output.path, "TRACERx_late_private_alteration_frequency.tsv"))


# Panel G — highlight-cases CTP heatmap (K206 / K153 / K220 / K136) ####
# Direct port of the `to_highlight_TRACERx_HM_without_TME.pdf` block from
# the original 12.2_tracerX_lesion_evolution.R — restricted to the 5 RCC
# CTPs (R1, R2, R4, R3, MP-Prolif) per the figure spec.
mut.data <- as.matrix(meta %>% dplyr::select(VHL:loss_14q))
rownames(mut.data) <- meta$sampleID
all_mut_mat <- matrix(
  ifelse(mut.data %in% c(1, 2, 3), "Alt",
         ifelse(mut.data == 0, "WT", as.character(mut.data))),
  nrow     = nrow(mut.data),
  ncol     = ncol(mut.data),
  dimnames = dimnames(mut.data))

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

# Shared legends
col_fun <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
wgii_co <- colorRamp2(c(0, 1),     c("white", "blue"))

ctp.legend  <- Legend(col_fun = col_fun, title = "CTPscore",
                      grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6))
wgii.legend <- Legend(col_fun = wgii_co, title = "WGII",
                      grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6))
mut.legend  <- Legend(labels = c("Alt", "WT", "N/A"), title = "Alt Status",
                      legend_gp = gpar(fill = c(Alt = "red", WT = "gray80", `N/A` = "white")),
                      border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                      ncol = 1)
ts.legend   <- Legend(labels = c("Early", "Intermediate", "Late", "Unc"),
                      title = "Transcriptomic Stage",
                      legend_gp = gpar(fill = c("darkgreen", "orange", "red", "gray70")),
                      border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                      ncol = 1)
traj.legend <- Legend(labels = c("PBRM1-like", "BAP1-like", "Unc"), title = "Trajectory",
                      legend_gp = gpar(fill = c("brown", "blue", "gray70")),
                      border = "black",
                      grid_height = unit(2, "mm"), grid_width = unit(2, "mm"),
                      title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 6),
                      ncol = 1)

to_highlight <- c("K153", "K206", "K220", "K136")
h <- plot_CTP_heatmap(
  meta       = meta,
  CTPscores  = CTPscores,
  mut_matrix = all_mut_mat,
  patients   = to_highlight,
  CTPs_use   = c("R1", "R2", "R4", "R3", "MP-Prolif"),
  row_split_vec = NULL)

pdf(here(output.path, "to_highlight_TRACERx_HM.pdf"), width = 5, height = 2.5)
draw(h, annotation_legend_list = list(ctp.legend, mut.legend, wgii.legend,
                                      ts.legend, traj.legend))
dev.off()

sessionInfo()

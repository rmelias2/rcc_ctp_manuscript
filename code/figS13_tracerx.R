#' ---
#' title: Figure S13 — TRACERx Renal supplementary panels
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
#' Panel D: Trajectory-concordance permutation test (10,000 shuffles of
#'          per-sample Trajectory labels across multi-region patients).
#' Panel E: TS vs N alterations violin (unpaired, multi-region samples)
#' Panel F: TS vs WGII violin (unpaired, multi-region samples)
#' Panel G: Paired Wilcoxon — mean N alterations per patient,
#'          Early/Int vs Late regions (paired patients only).
#' Panel H: Same paired layout for mean WGII.
#' Panel I: Patient-level TS distribution by published TRACERx EvoType,
#'          per-patient TS = "latest" call across regions
#'          (Late > Int > Early > Other).
#' Panel J: Per-alteration frequency across TS-Discordant patients
#'          (Early/Int Private | Shared | Late Private).
#' Panels are assembled in figS13.R.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(ggpubr)
library(ComplexHeatmap)
library(circlize)
library(ggbeeswarm)

set.seed(123)

here::i_am("code/figS13_tracerx.R")
output.path <- here("output/figS13/figS13_tracerx")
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


# Panels E + F — TS vs N alterations / WGII (unpaired) ####
TS.col <- c("Early" = "darkgreen", "Intermediate" = "orange",
            "Int"   = "orange",     "Late"          = "red")
pair_TS <- list(c("Early", "Intermediate"), c("Intermediate", "Late"))

pt_to_mm <- 8 / .pt
theme_S13 <- theme_classic(base_size = 8) +
  theme(text = element_text(family = "Arial", size = 8), axis.text = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8), plot.margin = margin(4, 4, 2, 2))
p_lab <- function(p) if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)

build_ts_violin <- function(df, ycol, ylab, out_pdf) {
  df_p <- df %>% filter(!is.na(TS), TS != "Unc", !is.na(.data[[ycol]])) %>%
    mutate(TS = factor(TS, levels = c("Early", "Intermediate", "Late")))
  pw <- function(a, b) p_lab(wilcox.test(df_p[[ycol]][df_p$TS == a], df_p[[ycol]][df_p$TS == b])$p.value)
  p <- ggplot(df_p, aes(x = TS, y = .data[[ycol]])) +
    geom_violin(aes(fill = TS), trim = FALSE, alpha = 0.6, color = NA) +
    geom_boxplot(aes(fill = TS), width = 0.18, outlier.shape = NA, linewidth = 0.25) +
    geom_quasirandom(size = 0.3, width = 0.2) +
    geom_bracket(xmin = c("Early", "Intermediate"), xmax = c("Intermediate", "Late"), y.position = max(df_p[[ycol]]) * c(1.12, 1.3),
                 label = c(pw("Early", "Intermediate"), pw("Intermediate", "Late")), tip.length = 0.01,
                 label.size = pt_to_mm, family = "Arial", size = 0.25) +
    scale_x_discrete(labels = c("Early", "Int", "Late")) +
    scale_fill_manual(values = TS.col, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.12))) +
    labs(x = NULL, y = ylab) + theme_S13
  ggsave(plot = p, filename = here(output.path, out_pdf), device = cairo_pdf, width = 1.4, height = 2)
  p
}

p_E <- build_ts_violin(multi.regions, "all_alterations", "N alterations per region",
                       "TRACERx_multi_region_TS_vs_all_alterations.pdf")
p_F <- build_ts_violin(multi.regions, "wgii", "WGII per region",
                       "TRACERx_multi_region_CTPmax_vs_WGII.pdf")


# Panels G + H — paired Early/Int vs Late ####
paired_df <- multi.regions %>%
  filter(CTP_stage %in% c("Early", "Late")) %>%
  mutate(CTP_stage = factor(recode(CTP_stage, Early = "Early/Int"), levels = c("Early/Int", "Late"))) %>%
  group_by(ptID, CTP_stage) %>%
  summarise(mean_all_alt = mean(all_alterations, na.rm = TRUE),
            mean_wgii    = mean(wgii,            na.rm = TRUE),
            .groups = "drop") %>%
  group_by(ptID) %>%
  filter(n_distinct(CTP_stage) == 2) %>%
  ungroup()

paired_panel <- function(df, y_col, y_label, out_pdf) {
  d <- df %>% filter(!is.nan(.data[[y_col]]), !is.na(.data[[y_col]])) %>% group_by(ptID) %>% filter(n() == 2) %>% ungroup()
  w <- d %>% dplyr::select(ptID, CTP_stage, y = all_of(y_col)) %>% pivot_wider(names_from = CTP_stage, values_from = y)
  wt <- wilcox.test(w$"Early/Int", w$"Late", paired = TRUE)
  cat(sprintf("%-14s paired Wilcoxon (n=%d patients): V = %.1f, p = %s\n", y_col, nrow(w), wt$statistic, format.pval(wt$p.value, digits = 3)))
  p <- ggplot(d, aes(CTP_stage, .data[[y_col]])) +
    geom_violin(aes(fill = CTP_stage), trim = FALSE, alpha = 0.6, color = NA) +
    geom_boxplot(aes(fill = CTP_stage), width = 0.18, outlier.shape = NA, linewidth = 0.25) +
    geom_line(aes(group = ptID), color = "gray60", linewidth = 0.25) + geom_point(size = 0.4) +
    geom_bracket(xmin = "Early/Int", xmax = "Late", y.position = max(d[[y_col]]) * 1.12, tip.length = 0.01,
                 label = paste0(p_lab(wt$p.value), "\nn = ", nrow(w)), label.size = pt_to_mm, family = "Arial", size = 0.25, vjust = -0.1) +
    scale_fill_manual(values = c("Early/Int" = "darkgreen", "Late" = "red"), guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.02, 0.25))) +
    labs(x = NULL, y = y_label) + theme_S13
  ggsave(plot = p, filename = here(output.path, out_pdf), device = cairo_pdf, width = 1.4, height = 2)
  p
}

p_G <- paired_panel(paired_df, "mean_all_alt", "Mean N alterations per patient",
                    "TRACERx_multi_region_CTP_Early_vs_Late_all_alterations_paired.pdf")
p_H <- paired_panel(paired_df, "mean_wgii", "Mean WGII per patient",
                    "TRACERx_multi_region_CTP_Early_vs_Late_WGII_paired.pdf")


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


# Heatmap helper ####
plot_CTP_heatmap <- function(meta, CTPscores, mut_matrix, patients,
                             mut_genes = c("VHL", "PBRM1", "BAP1", "SETD2",
                                           "PTEN", "TSC1", "TP53", "loss_9p"),
                             CTPs_use = c("R1", "R2", "R4", "R3", "MP-Prolif"),
                             row_split_vec = NULL, fs = 8, rh = 0.28,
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
                          annotation_name_gp = gpar(fontsize = fs),
                          simple_anno_size = unit(rh, "cm"))

  traj_vec <- as.character(meta_sub$Trajectory)
  traj_vec[is.na(traj_vec)] <- "Unc"
  traj_vec <- factor(traj_vec, levels = c("PBRM1-like", "BAP1-like", "Unc"))

  ha_bot <- HeatmapAnnotation(
    df  = data.frame(TS = meta_sub$TS, Trajectory = traj_vec),
    col = list(TS = ts_cols, Trajectory = traj_cols),
    na_col = "white", show_legend = FALSE,
    annotation_name_gp = gpar(fontsize = fs),
    simple_anno_size   = unit(rh, "cm"))

  Heatmap(mat, top_annotation = ha, bottom_annotation = ha_bot,
          name = "CTPscore", col = heat_col,
          cluster_rows = FALSE, show_heatmap_legend = FALSE,
          cluster_columns = TRUE, show_column_dend = FALSE,
          column_split = meta_sub$ptID,
          show_column_names = FALSE,
          column_title_rot = 45, column_title_gp = gpar(fontsize = fs),
          show_row_names = TRUE, row_split = row_split_vec,
          row_names_gp = gpar(fontsize = fs), height = unit(length(CTPs_use) * rh, "cm"))
}


# Legends (shared across A/B/C) ####
col_fun  <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
wgii_co  <- colorRamp2(c(0, 1),     c("white", "blue"))

lgp <- list(title_gp = gpar(fontsize = 8, fontfamily = "Arial"), labels_gp = gpar(fontsize = 8, fontfamily = "Arial"))
ctp.legend  <- do.call(Legend, c(list(col_fun = col_fun, title = "CTPscore", at = c(-4, 0, 4),
                                      direction = "horizontal", legend_width = unit(15, "mm")), lgp))
wgii.legend <- do.call(Legend, c(list(col_fun = wgii_co, title = "WGII", at = c(0, 0.5, 1), border = "black",
                                      direction = "horizontal", legend_width = unit(15, "mm")), lgp))
mut.legend  <- do.call(Legend, c(list(labels = c("Alt", "WT", "N/A"), title = "Alteration", nrow = 2, border = "black",
                                      legend_gp = gpar(fill = c("red", "lightgray", "white"))), lgp))
ts.legend   <- do.call(Legend, c(list(labels = c("Early", "Intermediate", "Late", "Unc"), title = "Transcriptomic stage", nrow = 2, border = "black",
                                      legend_gp = gpar(fill = c("darkgreen", "orange", "red", "gray70"))), lgp))
traj.legend <- do.call(Legend, c(list(labels = c("PBRM1-like", "BAP1-like", "Unc"), title = "Trajectory", nrow = 2, border = "black",
                                      legend_gp = gpar(fill = c("brown", "blue", "gray70"))), lgp))
leg_ABC <- packLegend(packLegend(ctp.legend, wgii.legend, mut.legend, row_gap = unit(2, "mm")),
                      packLegend(ts.legend, traj.legend, row_gap = unit(2, "mm")),
                      direction = "horizontal", column_gap = unit(5, "mm"))


# Panels A/B/C — Early-only / Late-only / EtoL CTP heatmaps ####
draw_HM <- function(et_label, out_pdf, fs = 8, rh = 0.28) {
  patients_to_plot <- pt_EtoL %>% filter(EtoL == et_label) %>% pull(ptID)
  h <- plot_CTP_heatmap(
    meta       = meta,
    CTPscores  = CTPscores,
    mut_matrix = all_mut_mat,
    patients   = patients_to_plot,
    CTPs_use   = c("R1", "R2", "R4", "R3", "MP-Prolif"),
    row_split_vec = NULL, fs = fs, rh = rh)
  cairo_pdf(here(output.path, out_pdf), width = 8, height = 2.5)
  draw(h, annotation_legend_list = list(leg_ABC))
  dev.off()
  h
}

hm_A <- draw_HM("Early only", "Early_only_TRACERx_HM.pdf", fs = 6, rh = 0.22)
hm_B <- draw_HM("Late only",  "Late_only_TRACERx_HM.pdf",  fs = 6, rh = 0.22)
hm_C <- draw_HM("EtoL",       "EtoL_TRACERx_HM.pdf")


# Panel D — Trajectory-concordance permutation test ####
multi_traj <- meta %>%
  filter(!is.na(Trajectory)) %>%
  group_by(ptID) %>%
  filter(n() > 1) %>%
  ungroup()

obs_concordance <- multi_traj %>%
  group_by(ptID) %>%
  summarise(is_concordant = n_distinct(Trajectory) == 1) %>%
  summarise(rate = mean(is_concordant)) %>%
  pull(rate)

set.seed(123)
n_perms <- 10000
null_dist <- replicate(n_perms, {
  shuffled_traj <- sample(multi_traj$Trajectory)
  multi_traj %>%
    mutate(shuffled = shuffled_traj) %>%
    group_by(ptID) %>%
    summarise(is_concordant = n_distinct(shuffled) == 1) %>%
    summarise(rate = mean(is_concordant)) %>%
    pull(rate)
})
p_val <- sum(null_dist >= obs_concordance) / n_perms

p_concordance <- ggplot(data.frame(concordance = null_dist),
                        aes(x = concordance)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "gray90", color = "gray70", linewidth = 0.2) +
  geom_density(color = "gray40", linewidth = 0.5) +
  geom_vline(xintercept = obs_concordance, color = "firebrick",
             linetype = "dashed", linewidth = 0.6) +
  annotate("text", x = obs_concordance + 0.03, y = Inf, vjust = 1.3, hjust = 0,
           label = sprintf("Observed\n%.2f\n%s", obs_concordance, if (p_val == 0) "p < 0.0001" else paste("p =", p_val)),
           color = "firebrick", size = pt_to_mm, family = "Arial") +
  labs(x = "Trajectory concordance", y = "Density") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.5)) +
  theme_S13

ggsave(plot = p_concordance,
       filename = here(output.path, "figS13D_Trajectory_Concordance_Permutation_Test.pdf"),
       width = 2.2, height = 2.0, device = cairo_pdf)


# Panel I — Patient-level TS by published TRACERx EvoType ####

ts_cols <- c("Early"        = "darkgreen",
               "Intermediate" = "orange",
               "Late"         = "red",
               "Other"        = "gray70")
ts_priority <- c("Late", "Intermediate", "Early", "Other")

evotype.levels <- c("Monodriver_VHL", "PBRM1_SETD2", "PBRM1_mTOR",
                    "PBRM1_sCNA", "BAP1_driven", "Multiple_Truncal_Drivers",
                    "VHL_wt", "non_driver_subtype", "undefined")

latest_ts <- function(x) {
  for (lvl in ts_priority) if (lvl %in% x) return(lvl)
  NA_character_
}

tx.anno <- as.data.frame(colData(se)) %>%
  filter(type != "NORMAL") %>%
  dplyr::select(sampleID, Patient = ptID, EvoType)

calls.F <- read_rds(here("output/3.06_score_ctps_tracerx/tracerx_calls.rds")) %>%
  inner_join(tx.anno, by = "sampleID") %>%
  mutate(TS_disp = if_else(is.na(TS), "Other", TS),
         TS_disp = factor(TS_disp,
                          levels = c("Early", "Intermediate", "Late", "Other")))

pt.F <- calls.F %>%
  group_by(Patient, EvoType) %>%
  summarise(TS_disp = latest_ts(TS_disp), .groups = "drop") %>%
  mutate(EvoType = factor(EvoType, levels = evotype.levels),
         TS_disp = factor(TS_disp,
                          levels = c("Early", "Intermediate", "Late", "Other")))

frac.F <- pt.F %>%
  filter(!is.na(EvoType)) %>%
  group_by(EvoType, TS_disp) %>%
  summarise(n = dplyr::n(), .groups = "drop_last") %>%
  mutate(frac = n / sum(n)) %>%
  ungroup()

total.F <- frac.F %>%
  group_by(EvoType) %>%
  summarise(total = sum(n), .groups = "drop")

g_F <- ggplot(frac.F, aes(x = EvoType, y = frac, fill = TS_disp)) +
  geom_col(color = "black", linewidth = 0.2, width = 0.75) +
  geom_text(aes(label = ifelse(frac >= 0.05,
                               paste0(round(frac * 100), "%"), "")),
            position = position_stack(vjust = 0.5),
            size = pt_to_mm, color = "white", family = "Arial") +
  geom_text(data = total.F, inherit.aes = FALSE,
            aes(x = EvoType, y = 1, label = total),
            vjust = -0.4, size = pt_to_mm, family = "Arial") +
  scale_fill_manual(values = ts_cols, name = "TS") +
  coord_cartesian(clip = "off") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(x = NULL, y = "Fraction of patients") +
  theme_classic(base_size = 8) +
  theme(axis.text.x      = element_text(size = 8, color = "black",
                                         angle = 30, hjust = 1),
        axis.text.y      = element_text(size = 8, color = "black"),
        axis.title       = element_text(size = 8),
        legend.title     = element_text(size = 8),
        legend.text      = element_text(size = 8),
        legend.key.size  = unit(3, "mm"),
        panel.grid       = element_blank(),
        plot.margin      = margin(12, 2, 2, 2),
        text             = element_text(family = "Arial", size = 8))

ggsave(here(output.path, "figS13I_TS_by_EvoType_patient_level.pdf"),
       g_F, width = 4.6, height = 2.6, device = cairo_pdf)
write.csv(as.data.frame.matrix(with(pt.F, table(EvoType, TS_disp))),
          here(output.path, "figS13I_TS_by_EvoType_patient_counts.csv"))


# Panel J — Late-Private alteration frequency in TS-Discordant patients ####
mr.J <- multi.regions %>% mutate(CTP_stage = recode(CTP_stage, Early = "Early/Int"))

pt_stage <- mr.J %>%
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

alt_mat <- mr.J %>%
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

j.order <- alt_freq %>% arrange(desc(n_late_priv + n_early_priv + n_shared), desc(n_late_priv)) %>% pull(alt)
p_J <- ggplot(mutate(alt_freq_plot, alt = factor(alt, j.order)), aes(alt, n, fill = class)) +
  geom_col(color = "black", linewidth = 0.2, position = position_stack(reverse = TRUE)) +
  scale_fill_manual(values = c("Late Private" = "red", "Shared" = "gray70", "Early/Int Private" = "darkgreen"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = paste0("Patients (of ", length(disc_pts), " TS-discordant)")) + theme_S13 +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5), legend.position = "top",
        legend.key.size = unit(3, "mm"), legend.text = element_text(size = 8))

ggsave(plot = p_J, filename = here(output.path, "figS13J_late_private_alteration_frequency.pdf"),
       width = 3.6, height = 2.4, device = cairo_pdf)
write_tsv(alt_freq, here(output.path, "figS13J_late_private_alteration_frequency.tsv"))


# Save panels for figS13.R ####
saveRDS(list(A = hm_A, B = hm_B, C = hm_C, legend = leg_ABC, D = p_concordance, E = p_E, F = p_F,
             G = p_G, H = p_H, I = g_F, J = p_J), here(output.path, "figS13_panels.rds"))


sessionInfo()

#' ---
#' title: Figure S14 — TS distribution by cohort / stage / BAP1-PBRM1
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Stacked-bar plots of Transcriptomic Stage (TS) call frequency:
#'   A) across the three training cohorts (TCGA, IM151, JR101), tumor only
#'   B) across TCGA AJCC stage I-IV
#'   C) Trajectory by BAP1 / PBRM1 / DM / WT (VHL-mut discovery cohort)
#'   D) TS by BAP1 / PBRM1 / DM / WT (same cohort as C)
#'   E) TS by BAP1 / PBRM1 / DM / WT, faceted by dataset
#'   F) Trajectory by BAP1 / PBRM1 / DM / WT, faceted by dataset
#'
#' Chi-square p-value annotated as subtitle on each panel.
#' Panels A-B adapted from code/10.7.4_TS_Stage_Distribution.R; C-E adapted
#' from code/scratch/TS_Trajectory_by_BAP1_PBRM1.R. TS calls come from
#' rC3TP via 3.01_score_ctps_bulk.

library(here)
library(tidyverse)
library(scales)
library(SummarizedExperiment)

here::i_am("code/figS14_TS_distribution.R")
output.path <- here("output/figS14_TS_distribution")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

pt_to_mm <- 8 / .pt


# Palettes ####
ts_cols   <- c("Early"        = "darkgreen",
               "Intermediate" = "orange",
               "Late"         = "red",
               "Other"        = "gray70")
traj_cols <- c("PBRM1-like" = "brown",
               "BAP1-like"  = "blue",
               "Unc"        = "gray70")


# Inputs ####
meta  <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
                  show_col_types = FALSE)
calls <- readRDS(here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>% as_tibble()
mut   <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
se    <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))

dataset.df <- as.data.frame(colData(se)) %>%
  dplyr::select(sampleID, dataset)


# Shared stacked-bar helper ####
make_stack <- function(d, x_col, cat_col, palette, legend,
                       facet_col = NULL, chi_x_col = x_col) {
  d_clean <- d %>% filter(!is.na(.data[[x_col]]), !is.na(.data[[cat_col]]))

  chi_label <- ""
  if (!is.null(chi_x_col) && is.null(facet_col)) {
    ct <- table(d_clean[[chi_x_col]], d_clean[[cat_col]])
    chi <- tryCatch(chisq.test(ct), error = function(e) NULL)
    if (!is.null(chi)) {
      p_fmt <- if (chi$p.value < 2.2e-16) "< 2.2e-16"
               else format.pval(chi$p.value, digits = 2, eps = 1e-16)
      chi_label <- paste0("p = ", p_fmt)
    }
  }

  grp_cols <- if (!is.null(facet_col)) c(facet_col, x_col) else x_col

  frac.df <- d_clean %>%
    group_by(across(all_of(grp_cols)), .data[[cat_col]]) %>%
    summarise(n = dplyr::n(), .groups = "drop_last") %>%
    mutate(frac = n / sum(n)) %>%
    ungroup()

  total.df <- frac.df %>%
    group_by(across(all_of(grp_cols))) %>%
    summarise(total = sum(n), .groups = "drop")

  p <- ggplot(frac.df,
              aes(x = .data[[x_col]], y = frac, fill = .data[[cat_col]])) +
    geom_col(color = "black", linewidth = 0.2, width = 0.75) +
    geom_text(aes(label = ifelse(frac >= 0.05,
                                 paste0(round(frac * 100), "%"), "")),
              position = position_stack(vjust = 0.5),
              size = pt_to_mm, color = "white", fontface = "bold") +
    geom_text(data = total.df, inherit.aes = FALSE,
              aes(x = .data[[x_col]], y = 1, label = total),
              vjust = -0.4, size = pt_to_mm) +
    scale_fill_manual(values = palette, name = legend) +
    scale_y_continuous(labels = percent_format(accuracy = 1),
                       expand = expansion(mult = c(0, 0.08))) +
    labs(x = NULL, y = "Fraction of group", subtitle = chi_label) +
    theme_classic(base_size = 8) +
    theme(axis.text.x      = element_text(size = 8, color = "black",
                                           angle = 30, hjust = 1),
          axis.text.y      = element_text(size = 8, color = "black"),
          axis.title       = element_text(size = 8),
          plot.subtitle    = element_text(size = 8, color = "black",
                                           margin = margin(b = 2)),
          strip.text       = element_text(size = 8, face = "bold"),
          strip.background = element_blank(),
          legend.title     = element_text(size = 8),
          legend.text      = element_text(size = 8),
          legend.key.size  = unit(3, "mm"),
          panel.grid       = element_blank(),
          plot.margin      = margin(2, 2, 2, 2),
          text             = element_text(family = "sans", size = 8))

  if (!is.null(facet_col)) {
    p <- p + facet_wrap(as.formula(paste("~", facet_col)), nrow = 1)
  }
  p
}


# Tumor-only TS frame for panels A / B ####
clin <- meta %>%
  filter(type == "Tumor") %>%
  left_join(calls, by = "sampleID") %>%
  mutate(TS = if_else(is.na(TS), "Other", TS),
         TS = factor(TS, levels = c("Early", "Intermediate", "Late", "Other")),
         cohort = factor(cohort, levels = c("TCGA", "IM151", "JR101")))


# Panel A — TS by cohort ####
g_A <- make_stack(clin, "cohort", "TS", ts_cols, "TS")
ggsave(here(output.path, "figS14A_TS_by_Cohort.pdf"),
       g_A, width = 2.8, height = 2.4)


# Panel B — TS by TCGA stage ####
tcga <- clin %>%
  filter(cohort == "TCGA", !is.na(Stage)) %>%
  mutate(Stage = factor(Stage, levels = c("Stage I", "Stage II",
                                          "Stage III", "Stage IV")))

g_B <- make_stack(tcga, "Stage", "TS", ts_cols, "TS")
ggsave(here(output.path, "figS14B_TS_by_TCGA_Stage.pdf"),
       g_B, width = 2.8, height = 2.4)


# BAP1/PBRM1 grouping for C/D/E ####
mut.matrix <- mut[, !is.na(mut["VHL", ])]
mut.df <- as.data.frame(t(mut.matrix)) %>%
  rownames_to_column("sampleID") %>%
  mutate(BAP1_PBRM1 = case_when(BAP1 == "Alt" & PBRM1 == "Alt" ~ "DM",
                                BAP1 == "Alt"                  ~ "BAP1",
                                PBRM1 == "Alt"                 ~ "PBRM1",
                                TRUE                           ~ "WT"),
         BAP1_PBRM1 = factor(BAP1_PBRM1, levels = c("BAP1", "PBRM1", "DM", "WT")))

plot.df <- calls %>%
  inner_join(mut.df %>% dplyr::select(sampleID, BAP1_PBRM1), by = "sampleID") %>%
  mutate(TS_disp         = if_else(is.na(TS), "Other", TS),
         TS_disp         = factor(TS_disp,
                                  levels = c("Early", "Intermediate", "Late", "Other")),
         Trajectory_disp = if_else(is.na(Trajectory), "Unc", Trajectory),
         Trajectory_disp = factor(Trajectory_disp,
                                  levels = c("PBRM1-like", "BAP1-like", "Unc")))


# Panel C — Trajectory by BAP1/PBRM1 ####
g_C <- make_stack(plot.df, "BAP1_PBRM1", "Trajectory_disp", traj_cols, "Trajectory")
ggsave(here(output.path, "figS14C_Trajectory_by_BAP1_PBRM1.pdf"),
       g_C, width = 2.8, height = 2.4)


# Panel D — TS by BAP1/PBRM1 ####
g_D <- make_stack(plot.df, "BAP1_PBRM1", "TS_disp", ts_cols, "TS")
ggsave(here(output.path, "figS14D_TS_by_BAP1_PBRM1.pdf"),
       g_D, width = 2.8, height = 2.4)


# Panel E — TS by BAP1/PBRM1, faceted by dataset ####
plot.ds.df <- plot.df %>%
  left_join(dataset.df, by = "sampleID") %>%
  filter(!is.na(dataset)) %>%
  mutate(dataset = factor(dataset, levels = c("TCGA", "IM151", "JR101")),
         ds_grp  = interaction(dataset, BAP1_PBRM1, drop = TRUE))

g_E <- make_stack(plot.ds.df, "BAP1_PBRM1", "TS_disp", ts_cols, "TS",
                  facet_col = "dataset", chi_x_col = "ds_grp")
ggsave(here(output.path, "figS14E_TS_by_BAP1_PBRM1_byDataset.pdf"),
       g_E, width = 5.5, height = 2.4)


# Panel F — Trajectory by BAP1/PBRM1, faceted by dataset ####
g_F <- make_stack(plot.ds.df, "BAP1_PBRM1", "Trajectory_disp",
                  traj_cols, "Trajectory",
                  facet_col = "dataset", chi_x_col = "ds_grp")
ggsave(here(output.path, "figS14F_Trajectory_by_BAP1_PBRM1_byDataset.pdf"),
       g_F, width = 5.5, height = 2.4)


# Underlying counts ####
write.csv(as.data.frame.matrix(with(clin, table(cohort, TS))),
          here(output.path, "figS14A_TS_by_Cohort_counts.csv"))
write.csv(as.data.frame.matrix(with(tcga, table(Stage, TS))),
          here(output.path, "figS14B_TS_by_TCGA_Stage_counts.csv"))
write.csv(as.data.frame.matrix(with(plot.df, table(BAP1_PBRM1, Trajectory_disp))),
          here(output.path, "figS14C_Trajectory_by_BAP1_PBRM1_counts.csv"))
write.csv(as.data.frame.matrix(with(plot.df, table(BAP1_PBRM1, TS_disp))),
          here(output.path, "figS14D_TS_by_BAP1_PBRM1_counts.csv"))
write.csv(plot.ds.df %>%
            dplyr::count(dataset, BAP1_PBRM1, TS_disp, name = "n"),
          here(output.path, "figS14E_TS_by_BAP1_PBRM1_byDataset_counts.csv"),
          row.names = FALSE)
write.csv(plot.ds.df %>%
            dplyr::count(dataset, BAP1_PBRM1, Trajectory_disp, name = "n"),
          here(output.path, "figS14F_Trajectory_by_BAP1_PBRM1_byDataset_counts.csv"),
          row.names = FALSE)


sessionInfo()

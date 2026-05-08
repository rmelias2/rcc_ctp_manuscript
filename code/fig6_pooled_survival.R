#' ---
#' title: Figure 6 — Pooled survival forest + cohort-level KM curves by TS
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: pooled univariate Cox forest plot across TCGA / IM151 / JR101
#' for each ccRCC CTP utilization (R1-R6, MP-Prolif), TME-* utilizations,
#' Trajectory (PBRM1-like vs BAP1-like), and Transcriptomic Stage
#' (Intermediate, Late vs Early). HR + 95% CI per term, faceted by cohort.
#' Panels B-D: cohort-level KM curves stratified by TS (Early /
#' Intermediate / Late / Other), TCGA on OS, IM151 + JR101 on PFS.
#'
#' Ports of code/10.7.0_TCGA_CTP_SURV.R, 10.7.1_IM151_Outcomes.R,
#' 10.7.2_JR101_surv.R, and 10.7.3_pooled_survival.R from the working repo.
#' CTP utilization + TS / Trajectory come from rC3TP via 3.01_score_ctps_bulk.

library(here)
library(tidyverse)
library(survival)
library(broom)
library(ggsurvfit)
library(scales)

here::i_am("code/fig6_pooled_survival.R")
output.path <- here("output/fig6_pooled_survival")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/cox_per_ctp.R"))
source(here("code/functions/survival_kmcurve.R"))


# Inputs ####
meta  <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
                  show_col_types = FALSE)
util  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
calls <- readRDS(here("output/3.01_score_ctps_bulk/CTP_calls.rds"))


# Build merged per-sample frame ####
util_df <- as.data.frame(t(util)) %>% rownames_to_column("sampleID")
calls_df <- calls %>% as_tibble()

clin <- meta %>%
  left_join(util_df,  by = "sampleID") %>%
  left_join(calls_df, by = "sampleID") %>%
  mutate(
    TS = if_else(is.na(TS), "Other", TS),
    TS = factor(TS, levels = c("Early", "Intermediate", "Late", "Other")),
    Trajectory = if_else(is.na(Trajectory), "Other", Trajectory),
    Trajectory = factor(Trajectory, levels = c("BAP1-like", "PBRM1-like", "Other"))
  )


# Univariate Cox per cohort ####
util_terms <- c("R1_util", "R2_util", "R3_util", "R4_util", "R5_util", "R6_util",
                "MP-Prolif_util",
                "TME-Endo_util", "TME-Myelo_util", "TME-Stroma_util", "TME-Tcell_util",
                "TS", "Trajectory")

tcga.cox  <- cox_univariate_per_ctp(
  clin %>% filter(cohort == "TCGA", !is.na(OS), !is.na(OS.time)),
  time = "OS.time", event = "OS", covariates = util_terms) %>%
  mutate(Dataset = "TCGA")

im151.cox <- cox_univariate_per_ctp(
  clin %>% filter(cohort == "IM151"),
  time = "PFS_MONTHS", event = "PFS_CENSOR", covariates = util_terms) %>%
  mutate(Dataset = "IM151")

jr101.cox <- cox_univariate_per_ctp(
  clin %>% filter(cohort == "JR101"),
  time = "PFS_MONTHS", event = "PFS_CENSOR", covariates = util_terms) %>%
  mutate(Dataset = "JR101")

univar <- bind_rows(tcga.cox, im151.cox, jr101.cox)
write_csv(univar, here(output.path, "univariate_cox_pooled.csv"))


# Forest panel A ####
target_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                  "MP-Prolif",
                  "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                  "Trajectory: PBRM1-like",
                  "TS: Intermediate", "TS: Late")

plot_data <- univar %>%
  mutate(
    term       = str_remove_all(term, "[\"`']"),
    clean_term = str_remove(term, "_util"),
    Label = case_when(
      clean_term == "TSIntermediate"        ~ "TS: Intermediate",
      clean_term == "TSLate"                ~ "TS: Late",
      clean_term == "TrajectoryPBRM1-like"  ~ "Trajectory: PBRM1-like",
      TRUE                                  ~ clean_term),
    HR       = exp(estimate),
    Lower_CI = exp(estimate - 1.96 * std.error),
    Upper_CI = exp(estimate + 1.96 * std.error),
    Significance = if_else(p.value < 0.05, "Significant", "NS")
  ) %>%
  filter(Label %in% target_order) %>%
  mutate(Label   = factor(Label, levels = rev(target_order)),
         Dataset = factor(Dataset, levels = c("TCGA", "IM151", "JR101")))

p_forest <- ggplot(plot_data, aes(x = HR, y = Label, color = Significance)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey60", size = 0.5) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.4, size = 0.5) +
  geom_point(size = 1.5) +
  facet_grid(~ Dataset) +
  scale_x_log10(breaks = c(0.5, 1, 2, 4), limits = c(0.3, 7)) +
  scale_color_manual(values = c("Significant" = "#D55E00", "NS" = "black")) +
  labs(x = "Hazard Ratio (95% CI)", y = NULL) +
  theme_classic(base_size = 10) +
  theme(strip.background      = element_rect(fill = "grey95", color = NA),
        strip.text            = element_text(face = "bold", size = 10),
        axis.text.y           = element_text(color = "black", size = 10,
                                             margin = margin(r = 5)),
        axis.text.x           = element_text(color = "black", size = 8),
        axis.line             = element_line(size = 0.5, color = "black"),
        panel.grid.major.x    = element_line(color = "grey92", size = 0.3),
        legend.position       = "bottom",
        legend.title          = element_blank(),
        legend.text           = element_text(size = 10))

ggsave(here(output.path, "Pooled_Survival_ForestPlot.pdf"),
       plot = p_forest, width = 6, height = 3)


# KM panels B/C/D — TS strata per cohort ####
ts_cols <- c("Early"        = "darkgreen",
             "Intermediate" = "orange",
             "Late"         = "red",
             "Other"        = "gray80")

km_tcga <- survival_kmcurve(
  Data = clin %>% filter(cohort == "TCGA", !is.na(OS), !is.na(OS.time)),
  groups = "TS", survival_time = "OS.time", survival_event = "OS",
  pval.x = 3, xaxis.label = "OS (mo)",
  subset_label = "All Pts", plot_colors = ts_cols)

ggsave(here(output.path, "TCGA_KIRC_OS_TS_allpts.pdf"),
       plot = km_tcga, width = 3, height = 4, dpi = 600)

km_im151 <- survival_kmcurve(
  Data = clin %>% filter(cohort == "IM151"),
  groups = "TS", survival_time = "PFS_MONTHS", survival_event = "PFS_CENSOR",
  pval.x = 3, xaxis.label = "PFS (mo)",
  subset_label = "All Pts", plot_colors = ts_cols)

ggsave(here(output.path, "IM151_PFS_TS_allpts.pdf"),
       plot = km_im151, width = 3, height = 4, dpi = 600)

km_jr101 <- survival_kmcurve(
  Data = clin %>% filter(cohort == "JR101"),
  groups = "TS", survival_time = "PFS_MONTHS", survival_event = "PFS_CENSOR",
  pval.x = 3, xaxis.label = "PFS (mo)",
  subset_label = "All Pts", plot_colors = ts_cols)

ggsave(here(output.path, "JR101_PFS_TS_allpts.pdf"),
       plot = km_jr101, width = 3, height = 4, dpi = 600)

sessionInfo()

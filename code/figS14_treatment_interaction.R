#' ---
#' title: Figure S14 — Treatment-interaction forest + 4 ARM x CTP KM panels
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: forest plot of ARM x CTP_util interaction HRs (95% CI) for
#' R1-R6, MP-Prolif, TME-*, Trajectory, and TS, separately in IM151 and
#' JR101. Sunitinib (S) is the reference arm in both trials; the
#' interaction term is exp(beta) for the comparator arm vs S within
#' CTP-utilizing samples.
#'   IM151: A/B (atezo + bev) vs S
#'   JR101: A/A (avelumab + axitinib) vs S
#' Panel B: 4 KM panels (PFS) — IM151 stratified by R1+/R1- and MP-Prolif+/-,
#' JR101 stratified by R1+/R1- and MP-Prolif+/-.
#'
#' Ports of the interaction blocks of code/10.7.1_IM151_Outcomes.R,
#' 10.7.2_JR101_surv.R, and 10.7.3_pooled_survival.R from the working
#' repo. CTP utilization comes from rC3TP via 3.01_score_ctps_bulk.

library(here)
library(tidyverse)
library(survival)
library(broom)
library(ggsurvfit)
library(scales)
library(patchwork)

here::i_am("code/figS14_treatment_interaction.R")
output.path <- here("output/figS14_treatment_interaction")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/cox_per_ctp.R"))
source(here("code/functions/survival_kmcurve_groups.R"))


# Inputs ####
meta  <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
                  show_col_types = FALSE)
util  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
calls <- readRDS(here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>% as_tibble()


util_df <- as.data.frame(t(util)) %>% rownames_to_column("sampleID")

clin <- meta %>%
  left_join(util_df, by = "sampleID") %>%
  left_join(calls,   by = "sampleID") %>%
  mutate(TS = if_else(is.na(TS), "Other", TS),
         TS = factor(TS, levels = c("Early", "Intermediate", "Late", "Other")),
         Trajectory = if_else(is.na(Trajectory), "Other", Trajectory),
         Trajectory = factor(Trajectory, levels = c("BAP1-like", "PBRM1-like", "Other")))


# Cohort-specific ARM factor (S = reference) ####
im151 <- clin %>%
  filter(cohort == "IM151") %>%
  mutate(ARM = factor(ARM, levels = c("S", "A/B")))

jr101 <- clin %>%
  filter(cohort == "JR101") %>%
  mutate(ARM = factor(ARM, levels = c("S", "A/A")))


# Interaction Cox per CTP ####
inter_terms <- c("R1_util", "R2_util", "R3_util", "R4_util", "R5_util", "R6_util",
                 "MP-Prolif_util",
                 "TME-Endo_util", "TME-Myelo_util", "TME-Stroma_util", "TME-Tcell_util",
                 "TS", "Trajectory")

im151.inter <- cox_interaction_per_ctp(
  im151, time = "PFS_MONTHS", event = "PFS_CENSOR",
  treatment = "ARM", covariates = inter_terms) %>%
  mutate(Dataset = "IM151")

jr101.inter <- cox_interaction_per_ctp(
  jr101, time = "PFS_MONTHS", event = "PFS_CENSOR",
  treatment = "ARM", covariates = inter_terms) %>%
  mutate(Dataset = "JR101")

inter_all <- bind_rows(im151.inter, jr101.inter)
write_csv(inter_all, here(output.path, "interaction_cox_results.csv"))


# Forest plot ####
target_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                  "MP-Prolif",
                  "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                  "Trajectory: PBRM1-like",
                  "TS: Intermediate", "TS: Late")

plot_inter <- inter_all %>%
  mutate(
    suffix = str_remove(term, ".*:"),
    suffix = str_remove_all(suffix, "[\"`']"),
    suffix = str_remove(suffix, "_util"),
    Label = case_when(
      suffix == "TSIntermediate"        ~ "TS: Intermediate",
      suffix == "TSLate"                ~ "TS: Late",
      suffix == "TrajectoryPBRM1-like"  ~ "Trajectory: PBRM1-like",
      TRUE                              ~ suffix),
    HR       = exp(estimate),
    Lower_CI = exp(estimate - 1.96 * std.error),
    Upper_CI = exp(estimate + 1.96 * std.error),
    Significance = if_else(p.value < 0.05, "Significant", "NS")) %>%
  filter(Label %in% target_order) %>%
  mutate(Label   = factor(Label, levels = rev(target_order)),
         Dataset = factor(Dataset, levels = c("IM151", "JR101")))

p_forest <- ggplot(plot_inter, aes(x = HR, y = Label, color = Significance)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey60", size = 0.5) +
  geom_errorbarh(aes(xmin = Lower_CI, xmax = Upper_CI), height = 0.4, size = 0.5) +
  geom_point(size = 1.5) +
  facet_grid(~ Dataset) +
  scale_x_log10(breaks = c(0.1, 0.5, 1, 2, 5)) +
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
        legend.title          = element_blank())

ggsave(here(output.path, "Pooled_Interaction_ForestPlot.pdf"),
       plot = p_forest, width = 5, height = 3)


# Helper to build joint ARM x CTP_util factor ####
make_arm_ctp <- function(df, ctp_util_col, arm_levels, util_label) {
  comparator <- setdiff(arm_levels, "S")  # the non-S level
  df %>%
    mutate(arm_ctp = case_when(
      .data[[ "ARM" ]] == comparator & .data[[ctp_util_col]] == 0 ~
        sprintf("%s (%s-)", comparator, util_label),
      .data[[ "ARM" ]] == comparator & .data[[ctp_util_col]] == 1 ~
        sprintf("%s (%s+)", comparator, util_label),
      .data[[ "ARM" ]] == "S"        & .data[[ctp_util_col]] == 0 ~
        sprintf("S (%s-)", util_label),
      .data[[ "ARM" ]] == "S"        & .data[[ctp_util_col]] == 1 ~
        sprintf("S (%s+)", util_label),
      TRUE ~ NA_character_))
}

km_arm_ctp <- function(df, ctp_util_col, arm_levels, util_label,
                       pval.x = 22, pval.y = 0.95) {
  comparator <- setdiff(arm_levels, "S")
  d <- make_arm_ctp(df, ctp_util_col, arm_levels, util_label) %>%
    filter(!is.na(arm_ctp))

  cols <- setNames(c("lightblue", "darkblue", "#f79d97", "red"),
                   c(sprintf("%s (%s-)", comparator, util_label),
                     sprintf("%s (%s+)", comparator, util_label),
                     sprintf("S (%s-)", util_label),
                     sprintf("S (%s+)", util_label)))
  comps <- list(
    c(sprintf("%s (%s-)", comparator, util_label), sprintf("S (%s-)", util_label)),
    c(sprintf("%s (%s+)", comparator, util_label), sprintf("S (%s+)", util_label))
  )

  survival_kmcurve_groups(
    Data           = d,
    groups         = "arm_ctp",
    survival_time  = "PFS_MONTHS",
    survival_event = "PFS_CENSOR",
    pval.x         = pval.x,
    pval.y         = pval.y,
    pval.hjust     = 1,
    xaxis.label    = "PFS (mo)",
    subset_label   = "All Pts",
    plot_colors    = cols,
    comparisons    = comps)
}


# 4 KM panels ####
p_im151_R1     <- km_arm_ctp(im151, "R1_util",        c("S", "A/B"), "R1",   pval.x = 22)
p_im151_Prolif <- km_arm_ctp(im151, "MP-Prolif_util", c("S", "A/B"), "MP-P", pval.x = 24)
p_jr101_R1     <- km_arm_ctp(jr101, "R1_util",        c("S", "A/A"), "R1",   pval.x = 22)
p_jr101_Prolif <- km_arm_ctp(jr101, "MP-Prolif_util", c("S", "A/A"), "MP-P", pval.x = 24)

ggsave(here(output.path, "IM151_R1_byarm_interaction.pdf"),
       plot = p_im151_R1,     width = 4, height = 4, dpi = 600)
ggsave(here(output.path, "IM151_Prolif_byarm_interaction.pdf"),
       plot = p_im151_Prolif, width = 4, height = 4, dpi = 600)
ggsave(here(output.path, "JR101_R1_byarm_interaction.pdf"),
       plot = p_jr101_R1,     width = 4, height = 4, dpi = 600)
ggsave(here(output.path, "JR101_Prolif_byarm_interaction.pdf"),
       plot = p_jr101_Prolif, width = 4, height = 4, dpi = 600)

sessionInfo()

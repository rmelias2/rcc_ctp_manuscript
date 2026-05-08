#' ---
#' title: Table S1 — Cohort characteristics
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build the cohort-overview gtsummary table (overall + stratified by
#' dataset) using the unified clinical metadata produced by
#' `1.06_dataprep_bulk_unified_meta`. Output: Table1_Cohort_Characteristics.docx.

library(here)
library(tidyverse)
library(gtsummary)
library(flextable)

here::i_am("code/tableS1_cohort_characteristics.R")
output.path <- here("output/tableS1_cohort_characteristics")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
meta <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"))


# Variables and factor formatting ####
vars_to_include <- c("type", "DNAseq", "TFEB_TFE3_call", "CDKN2A_call", "sex",
                     "Grade", "Stage", "IMDC_RISK_SCORE", "ARM",
                     "OS_avail", "PFS_avail")

meta <- meta %>%
  mutate(across(all_of(vars_to_include),
                ~ fct_relevel(fct_na_value_to_level(as.factor(.), level = "N/A"),
                              "N/A", after = Inf)))

attr(meta$dataset,         "label") <- "Dataset"
attr(meta$type,            "label") <- "Tissue Type"
attr(meta$DNAseq,          "label") <- "DNAseq Available"
attr(meta$TFEB_TFE3_call,  "label") <- "TFEB/TFE3 Fusion Annotation"
attr(meta$CDKN2A_call,     "label") <- "CDKN2A Deletion Annotation"
attr(meta$sex,             "label") <- "Sex"
attr(meta$Grade,           "label") <- "Nuclear Grade"
attr(meta$Stage,           "label") <- "Clinical Stage"
attr(meta$IMDC_RISK_SCORE, "label") <- "IMDC Score"
attr(meta$ARM,             "label") <- "Treatment Arm"
attr(meta$OS_avail,        "label") <- "OS Annotation"
attr(meta$PFS_avail,       "label") <- "PFS Annotation"


# Overall summary ####
tbl_overall <- meta %>%
  dplyr::select(all_of(vars_to_include)) %>%
  tbl_summary(
    statistic = list(all_categorical() ~ "{n} ({p}%)"),
    digits    = all_categorical() ~ c(0, 1),
    missing   = "no",
    type      = list(everything() ~ "categorical")
  ) %>%
  modify_footnote(all_stat_cols() ~ NA) %>%
  bold_labels() %>%
  italicize_levels()


# Stratified by dataset ####
tbl_strat <- meta %>%
  dplyr::select(all_of(vars_to_include), dataset) %>%
  tbl_summary(
    by        = dataset,
    statistic = list(all_categorical() ~ "{n} ({p}%)"),
    digits    = all_categorical() ~ c(0, 1),
    missing   = "no"
  ) %>%
  modify_header(all_stat_cols() ~ "**{level}**\nN = {n}") %>%
  modify_footnote(all_stat_cols() ~ NA) %>%
  bold_labels() %>%
  italicize_levels()


# Merge and write ####
tbl_merged_gts <- tbl_merge(
  tbls        = list(tbl_overall, tbl_strat),
  tab_spanner = c(NA, "**By Dataset**")
) %>%
  modify_caption("**Table S1. Cohort Characteristics**")

tbl_merged_gts %>%
  as_flex_table() %>%
  flextable::save_as_docx(path = here(output.path, "Table1_Cohort_Characteristics.docx"))

sessionInfo()

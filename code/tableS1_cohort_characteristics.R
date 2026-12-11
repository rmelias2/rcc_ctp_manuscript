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
source(here("code/functions/word_table.R"))

here::i_am("code/tableS1_cohort_characteristics.R")
output.path <- here("output/tableS1_cohort_characteristics")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
meta <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"))


# Variables and factor formatting ####
binary_vars <- c("DNAseq", "TFEB_TFE3_call", "CDKN2A_call", "OS_avail", "PFS_avail")
vars_to_include <- c("type", "sex", "Grade", "Stage", "IMDC_RISK_SCORE", "ARM", binary_vars)

meta <- meta %>%
  mutate(across(all_of(setdiff(vars_to_include, binary_vars)),
                ~ fct_drop(fct_relevel(fct_na_value_to_level(as.factor(.), level = "N/A"), "N/A", after = Inf))))

labels <- list(type = "Tissue type", sex = "Sex", Grade = "Fuhrman grade", Stage = "AJCC stage",
               IMDC_RISK_SCORE = "IMDC risk", ARM = "Treatment arm", DNAseq = "DNA sequencing available",
               TFEB_TFE3_call = "TFE3/TFEB fusion annotated", CDKN2A_call = "CDKN2A status annotated",
               OS_avail = "OS annotated", PFS_avail = "PFS annotated")


# Summary, overall and by dataset ####
tbl <- meta %>%
  dplyr::select(all_of(vars_to_include), dataset) %>%
  tbl_summary(
    by        = dataset,
    label     = labels,
    type      = c(list(all_of(setdiff(vars_to_include, binary_vars)) ~ "categorical"),
                  map(binary_vars, ~ as.formula(paste0(.x, " ~ 'dichotomous'")))),
    value     = map(binary_vars, ~ as.formula(paste0(.x, " ~ 'Yes'"))),
    statistic = list(all_categorical() ~ "{n} ({p}%)"),
    digits    = all_categorical() ~ c(0, 1),
    missing   = "no"
  ) %>%
  add_overall(last = FALSE, col_label = "**All**  \nN = {N}") %>%
  modify_header(label ~ "**Characteristic**", all_stat_cols(stat_0 = FALSE) ~ "**{level}**  \nN = {n}") %>%
  modify_footnote(everything() ~ NA) %>%
  bold_labels()


# Write ####
ft <- tbl %>% as_flex_table() %>%
  add_footer_lines(c("Values are n (%). N/A, not available or not applicable.",
                     "AJCC, American Joint Committee on Cancer; A/A, avelumab + axitinib; A/B, atezolizumab + bevacizumab; IM151, IMmotion151; IMDC, International Metastatic RCC Database Consortium; JR101, JAVELIN Renal 101; OS, overall survival; PFS, progression-free survival; S, sunitinib; TCGA, The Cancer Genome Atlas Kidney Renal Clear Cell Carcinoma (TCGA-KIRC).")) %>%
  word_table(size = 8)
ft <- fontsize(ft, size = 7, part = "footer")

doc <- officer::read_docx()
doc <- word_heading(doc, "Table S1. Cohort characteristics") %>% body_add_flextable(ft)
print(doc, target = here(output.path, "Table1_Cohort_Characteristics.docx"))

sessionInfo()

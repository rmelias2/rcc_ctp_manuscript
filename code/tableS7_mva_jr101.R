#' ---
#' title: Table S7 — Multivariable Cox of TS on JR101 PFS (ARM + TS)
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' MVA Cox: PFS ~ Treatment Arm + Transcriptomic Stage in JAVELIN-Renal-101.
#' Sunitinib (S) is the reference arm; A/A = avelumab + axitinib.
#' Port of code/10.7.2_JR101_surv.R (TES MVA block).

library(here)
library(tidyverse)
library(survival)
library(gtsummary)
library(flextable)

here::i_am("code/tableS7_mva_jr101.R")
output.path <- here("output/tableS7_mva_jr101")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/build_clinical_with_ctp.R"))


# Inputs ####
clin <- build_clinical_with_ctp(
  meta_path  = here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
  util_path  = here("output/3.01_score_ctps_bulk/CTP_util.rds"),
  calls_path = here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>%
  filter(cohort == "JR101") %>%
  mutate(ARM = factor(ARM, levels = c("S", "A/A")))

clin$survival_obj <- Surv(clin$PFS_MONTHS, clin$PFS_CENSOR)

attr(clin$ARM, "label") <- "Treatment Arm"
attr(clin$TS,  "label") <- "Transcriptomic Stage"


# MVA ####
mva <- coxph(survival_obj ~ ARM + TS, data = clin)
saveRDS(mva, here(output.path, "mva_model.rds"))


# Pretty table ####
tbl <- tbl_regression(
  mva, exponentiate = TRUE,
  pvalue_fun = ~ style_pvalue(.x, digits = 3)) %>%
  add_global_p() %>%
  add_n(location = "level") %>%
  bold_labels() %>%
  italicize_levels() %>%
  modify_header(label    = "**Characteristic**",
                n        = "**N**",
                estimate = "**HR**",
                conf.low = "**95% CI**",
                p.value  = "**p-value**") %>%
  modify_caption("**Table S7. MVA JR101 — PFS ~ ARM + TS**")

tbl %>% as_flex_table() %>%
  flextable::save_as_docx(path = here(output.path, "tableS7_mva_jr101.docx"))

sessionInfo()

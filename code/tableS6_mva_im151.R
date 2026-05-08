#' ---
#' title: Table S6 — Multivariable Cox of TS on IM151 PFS (ARM + IMDC + TS)
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' MVA Cox: PFS ~ Treatment Arm + IMDC Risk + Transcriptomic Stage in
#' IM151. Sunitinib (S) is the reference arm; A/B = atezolizumab +
#' bevacizumab. Port of code/10.7.1_IM151_Outcomes.R (TES MVA block).

library(here)
library(tidyverse)
library(survival)
library(gtsummary)
library(flextable)

here::i_am("code/tableS6_mva_im151.R")
output.path <- here("output/tableS6_mva_im151")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/build_clinical_with_ctp.R"))


# Inputs ####
clin <- build_clinical_with_ctp(
  meta_path  = here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
  util_path  = here("output/3.01_score_ctps_bulk/CTP_util.rds"),
  calls_path = here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>%
  filter(cohort == "IM151") %>%
  mutate(ARM             = factor(ARM, levels = c("S", "A/B")),
         IMDC_RISK_SCORE = factor(IMDC_RISK_SCORE,
                                  levels = c("Favorable", "Intermediate", "Poor")))

clin$survival_obj <- Surv(clin$PFS_MONTHS, clin$PFS_CENSOR)

attr(clin$ARM,             "label") <- "Treatment Arm"
attr(clin$IMDC_RISK_SCORE, "label") <- "IMDC Risk Score"
attr(clin$TS,              "label") <- "Transcriptomic Stage"


# MVA ####
mva <- coxph(survival_obj ~ ARM + IMDC_RISK_SCORE + TS, data = clin)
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
  modify_caption("**Table S6. MVA IM151 — PFS ~ ARM + IMDC + TS**")

tbl %>% as_flex_table() %>%
  flextable::save_as_docx(path = here(output.path, "tableS6_mva_im151.docx"))

sessionInfo()

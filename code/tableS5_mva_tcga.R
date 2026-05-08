#' ---
#' title: Table S5 — Multivariable Cox of TS on TCGA OS (Stage + Grade + TS)
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' MVA Cox: OS ~ Stage + Nuclear Grade + Transcriptomic Stage in TCGA-KIRC.
#' TS comes from rC3TP via 3.01_score_ctps_bulk. NA TS recoded to "Other".
#' Port of code/10.7.0_TCGA_CTP_SURV.R (TES MVA block).

library(here)
library(tidyverse)
library(survival)
library(gtsummary)
library(flextable)

here::i_am("code/tableS5_mva_tcga.R")
output.path <- here("output/tableS5_mva_tcga")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/build_clinical_with_ctp.R"))


# Inputs ####
clin <- build_clinical_with_ctp(
  meta_path  = here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
  util_path  = here("output/3.01_score_ctps_bulk/CTP_util.rds"),
  calls_path = here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>%
  filter(cohort == "TCGA", !is.na(OS), !is.na(OS.time)) %>%
  mutate(Stage = factor(Stage, levels = c("Stage I", "Stage II",
                                          "Stage III", "Stage IV")),
         # Collapse G1 + G2 because G1 has very few events; the
         # separate-level fit drives Cox MLE to ±Inf.
         Grade = case_when(Grade %in% c("G1", "G2") ~ "G1/G2",
                           TRUE                      ~ Grade),
         Grade = factor(Grade, levels = c("G1/G2", "G3", "G4")))

clin$survival_obj <- Surv(clin$OS.time, clin$OS)

attr(clin$Stage, "label") <- "Stage"
attr(clin$Grade, "label") <- "Nuclear Grade"
attr(clin$TS,    "label") <- "Transcriptomic Stage"


# MVA ####
mva <- coxph(survival_obj ~ Stage + Grade + TS, data = clin)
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
  modify_caption("**Table S5. MVA TCGA — OS ~ Stage + Grade + TS**")

tbl %>% as_flex_table() %>%
  flextable::save_as_docx(path = here(output.path, "tableS5_mva_tcga.docx"))

sessionInfo()

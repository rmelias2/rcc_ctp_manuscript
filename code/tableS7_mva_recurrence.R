#' ---
#' title: Table S7 — Multivariable Cox models of transcriptomic stage, recurrence after nephrectomy
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' TCGA stage I-III PFI ~ Stage + Grade + TS (one sample per patient); IMmotion010 DFS ~ Arm + Risk group + TS.
#' Overall and progression-free survival models are Table S6.

library(here)
library(tidyverse)
library(survival)
library(flextable)

here::i_am("code/tableS7_mva_recurrence.R")
output.path <- here("output/tableS7_mva_recurrence")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/build_clinical_with_ctp.R"))
source(here("code/functions/first_tcga_sample.R"))
source(here("code/functions/word_table.R"))


# Inputs ####
clin <- build_clinical_with_ctp(
  meta_path  = here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
  util_path  = here("output/3.01_score_ctps_bulk/CTP_util.rds"),
  calls_path = here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>%
  filter(type == "Tumor")
cdr <- readxl::read_excel(here("data/PANCAN/raw_download/TCGA-CDR-SupplementalTableS1.xlsx"),
                          sheet = 1, guess_max = 20000, .name_repair = "unique_quiet") %>%
  filter(type == "KIRC") %>%
  transmute(ptID = bcr_patient_barcode, PFI = as.numeric(PFI), PFI.time = as.numeric(PFI.time) / 30.44)
imm <- read_csv(here("data/IMM010/Metadata_IMmotion010_Baseline_TranscriptomicsOnly_20260603_RoyCTP.csv"),
                show_col_types = FALSE) %>%
  transmute(time = DFS_MONTHS, event = as.integer(DFS_CENSOR),
            ARM = factor(TREATMENT_ARM, levels = c("PLACEBO", "ATEZOLIZUMAB"), labels = c("Placebo", "Atezolizumab")),
            Risk = factor(SCORE, levels = c("T2/T3a", "T3b/c/T4/N+", "M1 NED")),
            TS = factor(TS, levels = levels(clin$TS)))

tcga <- clin %>% filter(cohort == "TCGA") %>% first_tcga_sample() %>%
  left_join(cdr, by = "ptID") %>%
  mutate(Stage = factor(Stage, levels = paste("Stage", c("I", "II", "III", "IV")), labels = c("I", "II", "III", "IV")),
         Grade = factor(recode(Grade, G1 = "G1-2", G2 = "G1-2"), levels = c("G1-2", "G3", "G4")))

sets <- list(
  `TCGA stage I-III PFI` = list(d = tcga %>% filter(Stage %in% c("I", "II", "III")) %>%
                                  transmute(time = PFI.time, event = PFI, Stage = droplevels(Stage), Grade, TS),
                                clin = "Stage + Grade"),
  `IMmotion010 DFS` = list(d = imm, clin = "ARM + Risk"))


# Models ####
fits <- imap(sets, function(s, nm) {
  d <- s$d %>% drop_na()
  cat(nm, ":", nrow(s$d), "patients ->", nrow(d), "complete cases,", sum(d$event), "events\n")
  m  <- coxph(as.formula(paste("Surv(time, event) ~", s$clin, "+ TS")), data = d)
  list(model = m, lrt = tibble(setting = nm, n = m$n, events = m$nevent, p.TS = anova(update(m, . ~ . - TS), m)[2, 4]))
})
saveRDS(map(fits, "model"), here(output.path, "mva_models.rds"))

coefs <- imap_dfr(fits, ~ broom::tidy(.x$model, exponentiate = TRUE, conf.int = TRUE) %>% mutate(setting = .y, .before = 1))
lrt   <- map_dfr(fits, "lrt")
print(coefs %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), n = Inf)
print(lrt)
write_csv(coefs, here(output.path, "tableS7_coefficients.csv"))
write_csv(lrt, here(output.path, "tableS7_LRT.csv"))


# Table ####
rows <- imap_dfr(fits, ~ cox_rows(.x$model, label = list(TS ~ "Transcriptomic stage", any_of("ARM") ~ "Arm", any_of("Risk") ~ "Risk group")) %>%
                   mutate(section = sprintf("%s (n = %d, %d events)", .y, .x$model$n, .x$model$nevent), .before = 1))
doc <- officer::read_docx() %>% word_heading("Table S7. Multivariable Cox models of transcriptomic stage and recurrence after nephrectomy", size = 11) %>%
  body_add_flextable(section_table(rows))
print(doc, target = here(output.path, "tableS7_mva_recurrence.docx"))

sessionInfo()

#' ---
#' title: Table S8 — Transcriptomic stage with BAP1/PBRM1 mutation class
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Clinical covariates as in Table S6 + BAP1/PBRM1 class (WT, PBRM1-only, BAP1-only, double mutant) + TS,
#' in tumors with mutation calls: TCGA OS (one sample per patient), IM151 PFS, JR101 PFS.
#' LRTs (CSV only): class without TS, class given TS, TS given class.

library(here)
library(tidyverse)
library(survival)
library(flextable)

here::i_am("code/tableS8_mva_ts_genomic.R")
output.path <- here("output/tableS8_mva_ts_genomic")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/build_clinical_with_ctp.R"))
source(here("code/functions/first_tcga_sample.R"))
source(here("code/functions/word_table.R"))


# Inputs ####
clin <- build_clinical_with_ctp(
  meta_path  = here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
  util_path  = here("output/3.01_score_ctps_bulk/CTP_util.rds"),
  calls_path = here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>%
  filter(type == "Tumor", !is.na(BAP1_PBRM1))

tcga <- clin %>% filter(cohort == "TCGA") %>% first_tcga_sample() %>%
  mutate(Stage = factor(Stage, levels = paste("Stage", c("I", "II", "III", "IV")), labels = c("I", "II", "III", "IV")),
         Grade = factor(recode(Grade, G1 = "G1-2", G2 = "G1-2"), levels = c("G1-2", "G3", "G4")))

sets <- list(
  `TCGA OS` = list(d = tcga %>% transmute(time = OS.time, event = OS, Stage, Grade, BAP1_PBRM1, TS),
                   clin = "Stage + Grade"),
  `IMmotion151 PFS` = list(d = clin %>% filter(cohort == "IM151") %>%
                             transmute(time = PFS_MONTHS, event = PFS_CENSOR, ARM = factor(ARM, levels = c("S", "A/B"), labels = c("Sunitinib", "Atezolizumab + bevacizumab")),
                                       IMDC = factor(IMDC_RISK_SCORE, levels = c("Favorable", "Intermediate", "Poor")), BAP1_PBRM1, TS),
                           clin = "ARM + IMDC"),
  `JAVELIN Renal 101 PFS` = list(d = clin %>% filter(cohort == "JR101") %>%
                                   transmute(time = PFS_MONTHS, event = PFS_CENSOR, ARM = factor(ARM, levels = c("S", "A/A"), labels = c("Sunitinib", "Avelumab + axitinib")), BAP1_PBRM1, TS),
                                 clin = "ARM"))


# Models ####
fits <- imap(sets, function(s, nm) {
  d <- s$d %>% drop_na()
  cat(nm, ":", nrow(s$d), "patients ->", nrow(d), "complete cases,", sum(d$event), "events\n")
  print(table(d$BAP1_PBRM1, d$event, dnn = c("class", "event")))
  m0 <- coxph(as.formula(paste("Surv(time, event) ~", s$clin)), data = d)
  mg <- update(m0, . ~ . + BAP1_PBRM1)
  mt <- update(m0, . ~ . + TS)
  m  <- update(mg, . ~ . + TS)
  list(model = m, lrt = tibble(setting = nm, n = m$n, events = m$nevent,
                               p.class = anova(m0, mg)[2, 4],
                               p.class.given.TS = anova(mt, m)[2, 4],
                               p.TS.given.class = anova(mg, m)[2, 4]))
})
saveRDS(map(fits, "model"), here(output.path, "mva_models.rds"))

coefs <- imap_dfr(fits, ~ broom::tidy(.x$model, exponentiate = TRUE, conf.int = TRUE) %>% mutate(setting = .y, .before = 1))
lrt   <- map_dfr(fits, "lrt")
print(coefs %>% filter(str_detect(term, "BAP1|TS")) %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), n = Inf)
print(lrt)
write_csv(coefs, here(output.path, "tableS8_coefficients.csv"))
write_csv(lrt, here(output.path, "tableS8_LRT.csv"))


# Table ####
rows <- imap_dfr(fits, ~ cox_rows(.x$model, label = list(TS ~ "Transcriptomic stage", any_of("ARM") ~ "Arm", any_of("IMDC") ~ "IMDC risk", BAP1_PBRM1 ~ "BAP1/PBRM1 class")) %>%
                   mutate(section = sprintf("%s (n = %d, %d events)", .y, .x$model$n, .x$model$nevent), .before = 1))
doc <- officer::read_docx() %>% word_heading("Table S8. Transcriptomic stage with BAP1/PBRM1 mutation class", size = 11) %>%
  body_add_flextable(section_table(rows))
print(doc, target = here(output.path, "tableS8_mva_ts_genomic.docx"))

sessionInfo()

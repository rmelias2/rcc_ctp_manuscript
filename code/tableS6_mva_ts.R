#' ---
#' title: Table S6 — Multivariable Cox models of transcriptomic stage and trajectory, overall and progression-free survival
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' TCGA OS ~ Stage + Grade + TS + Trajectory (one sample per patient); IM151 PFS ~ Arm + IMDC + TS + Trajectory;
#' JR101 PFS ~ Arm + TS + Trajectory. Trajectory Other is the same tumors as TS Other, so it has no coefficient
#' of its own. TS p values with and without Trajectory are compared. Recurrence models are Table S7.

library(here)
library(tidyverse)
library(survival)
library(flextable)

here::i_am("code/tableS6_mva_ts.R")
output.path <- here("output/tableS6_mva_ts")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/build_clinical_with_ctp.R"))
source(here("code/functions/first_tcga_sample.R"))
source(here("code/functions/word_table.R"))


# Inputs ####
clin <- build_clinical_with_ctp(
  meta_path  = here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
  util_path  = here("output/3.01_score_ctps_bulk/CTP_util.rds"),
  calls_path = here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>%
  filter(type == "Tumor") %>%
  mutate(Trajectory = fct_relevel(Trajectory, "PBRM1-like"))

tcga <- clin %>% filter(cohort == "TCGA") %>% first_tcga_sample() %>%
  mutate(Stage = factor(Stage, levels = paste("Stage", c("I", "II", "III", "IV")), labels = c("I", "II", "III", "IV")),
         Grade = factor(recode(Grade, G1 = "G1-2", G2 = "G1-2"), levels = c("G1-2", "G3", "G4")))

sets <- list(
  `TCGA OS` = list(d = tcga %>% transmute(time = OS.time, event = OS, Stage, Grade, TS, Trajectory),
                   clin = "Stage + Grade"),
  `IMmotion151 PFS` = list(d = clin %>% filter(cohort == "IM151") %>%
                             transmute(time = PFS_MONTHS, event = PFS_CENSOR, ARM = factor(ARM, levels = c("S", "A/B"), labels = c("Sunitinib", "Atezolizumab + bevacizumab")),
                                       IMDC = factor(IMDC_RISK_SCORE, levels = c("Favorable", "Intermediate", "Poor")), TS, Trajectory),
                           clin = "ARM + IMDC"),
  `JAVELIN Renal 101 PFS` = list(d = clin %>% filter(cohort == "JR101") %>%
                                   transmute(time = PFS_MONTHS, event = PFS_CENSOR, ARM = factor(ARM, levels = c("S", "A/A"), labels = c("Sunitinib", "Avelumab + axitinib")), TS, Trajectory),
                                 clin = "ARM"))


# Models ####
fits <- imap(sets, function(s, nm) {
  d <- s$d %>% drop_na()
  cat(nm, ":", nrow(s$d), "patients ->", nrow(d), "complete cases,", sum(d$event), "events\n")
  stopifnot(identical(d$TS == "Other", d$Trajectory == "Other"))
  m0 <- coxph(as.formula(paste("Surv(time, event) ~", s$clin, "+ TS")), data = d)
  m  <- update(m0, . ~ . + Trajectory)
  ts <- function(f) broom::tidy(f) %>% filter(str_detect(term, "^TS")) %>% select(term, p.value)
  list(model = m, n = m$n, events = m$nevent,
       ts = full_join(ts(m0), ts(m), by = "term", suffix = c(".without.trajectory", ".with.trajectory")) %>% mutate(setting = nm, .before = 1))
})
saveRDS(map(fits, "model"), here(output.path, "mva_models.rds"))

coefs <- imap_dfr(fits, ~ broom::tidy(.x$model, exponentiate = TRUE, conf.int = TRUE) %>% mutate(setting = .y, .before = 1))
ts.p  <- map_dfr(fits, "ts")
print(coefs %>% mutate(across(where(is.numeric), ~ signif(.x, 3))), n = Inf)
cat("\nTS Wald p without and with Trajectory in the model:\n"); print(ts.p %>% mutate(across(where(is.numeric), ~ signif(.x, 2))))
write_csv(coefs, here(output.path, "tableS6_coefficients.csv"))
write_csv(ts.p, here(output.path, "tableS6_TS_p_with_without_trajectory.csv"))


# Table ####
rows <- imap_dfr(fits, ~ cox_rows(.x$model, label = list(TS ~ "Transcriptomic stage", Trajectory ~ "Trajectory", any_of("ARM") ~ "Arm", any_of("IMDC") ~ "IMDC risk")) %>%
                   mutate(section = sprintf("%s (n = %d, %d events)", .y, .x$n, .x$events), .before = 1))
doc <- officer::read_docx() %>% word_heading("Table S6. Multivariable Cox models of transcriptomic stage and trajectory, overall and progression-free survival", size = 11) %>%
  body_add_flextable(section_table(rows))
print(doc, target = here(output.path, "tableS6_mva_ts.docx"))

sessionInfo()

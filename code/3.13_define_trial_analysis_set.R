#' ---
#' title: Trial analysis set (IM151, JR101, IM150)
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One row per patient for the three randomized first-line trials, with TS, trajectory and the
#' CTPscores and utilization of the four TME programs: IM151 and JR101 scores from 3.01, IM150
#' from 3.12. ARM: sunitinib vs IO + VEGF (atezolizumab + bevacizumab in IM151 /
#' IM150; avelumab + axitinib in JR101). The IM150 atezolizumab monotherapy arm is kept with
#' treatment = "Atezolizumab" and ARM = NA. PFS in months; event 1 = progression or death.

library(here)
library(tidyverse)

here::i_am("code/3.13_define_trial_analysis_set.R")
output.path <- here("output/3.13_define_trial_analysis_set")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
tme  <- c("TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma")
meta <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"), show_col_types = FALSE)
im150 <- as.data.frame(SummarizedExperiment::colData(readRDS(here("output/1.15_dataprep_bulk_IM150/im150_se.rds"))))

scores <- list(
  disc  = map(c(z = "CTP_zscores", u = "CTP_util", calls = "CTP_calls"), ~ readRDS(here("output/3.01_score_ctps_bulk", paste0(.x, ".rds")))),
  im150 = map(c(z = "CTP_zscores", u = "CTP_util", calls = "CTP_calls"), ~ readRDS(here("output/3.12_score_ctps_IM150", paste0(.x, ".rds")))))


# Clinical ####
clin <- bind_rows(
  meta %>% filter(cohort %in% c("IM151", "JR101")) %>%
    transmute(sampleID, cohort, treatment = recode(ARM, S = "Sunitinib", `A/B` = "Atezolizumab + bevacizumab",
                                                   `A/A` = "Avelumab + axitinib"),
              time = PFS_MONTHS, event = PFS_CENSOR),
  im150 %>% transmute(sampleID, cohort, treatment = ARM, time = PFS_MONTHS, event = PFS_CENSOR))
cat("Patients:\n"); print(table(clin$cohort, clin$treatment))
stopifnot(!anyDuplicated(clin$sampleID), !anyNA(clin$time), !anyNA(clin$event))


# TS + TME programs ####
tme_frame <- function(s, ids) {
  z <- t(s$z[tme, ids]); u <- t(s$u[paste0(tme, "_util"), ids])
  tibble(sampleID = ids) %>%
    bind_cols(as_tibble(z), as_tibble(u)) %>%
    left_join(as_tibble(s$calls) %>% select(sampleID, TS, Trajectory), by = "sampleID")
}
tm <- bind_rows(tme_frame(scores$disc,  clin$sampleID[clin$cohort != "IM150"]),
                tme_frame(scores$im150, clin$sampleID[clin$cohort == "IM150"]))

d <- clin %>% inner_join(tm, by = "sampleID") %>%
  mutate(cohort = factor(cohort, levels = c("IM151", "JR101", "IM150")),
         ARM    = factor(case_when(treatment == "Sunitinib" ~ "Sunitinib",
                                   treatment == "Atezolizumab" ~ NA_character_,
                                   TRUE ~ "IO + VEGF"), levels = c("Sunitinib", "IO + VEGF")),
         TS     = factor(replace_na(TS, "Other"), levels = c("Early", "Intermediate", "Late", "Other")))
stopifnot(nrow(d) == nrow(clin))
cat("\nAnalysis set:", nrow(d), "patients\n"); print(table(d$cohort, d$ARM, useNA = "ifany"))

saveRDS(d, here(output.path, "trial_analysis_set.rds"))
write_csv(d, here(output.path, "trial_analysis_set.csv"))

sessionInfo()

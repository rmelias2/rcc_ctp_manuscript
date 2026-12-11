#' ---
#' title: Figure S14 — Transcriptomic stage and trajectory by BAP1/PBRM1 genomic subtype
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Tumors with DNA sequencing in TCGA (one sample per patient), IM151 and JR101 (VHL status known),
#' by BAP1/PBRM1 class (BAP1, PBRM1, DM = both, WT = neither):
#'   A  TS by BAP1/PBRM1 class      B  Trajectory by BAP1/PBRM1 class
#' TCGA-KIRC overall survival by TS, one sample per patient:
#'   C  PBRM1-mutant (BAP1 wild-type)   D  BAP1/PBRM1 wild-type
#' Bars: chi-square test. KM: log-rank test (in panel); Cox HR vs Early, unadjusted and, for Late,
#' adjusted for AJCC stage and grade (G1-2 combined), written to CSV only. Panels are assembled in figS14.R.

library(here)
library(tidyverse)
library(survival)
library(ggsurvfit)
library(scales)

here::i_am("code/figS14_genomic_subtypes.R")
output.path <- here("output/figS14/figS14_genomic_subtypes")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/km_panel.R"))
source(here("code/functions/stack_bar.R"))
source(here("code/functions/first_tcga_sample.R"))


# Palettes ####
ts.cols   <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red", "Other" = "gray70")
traj.cols <- c("PBRM1-like" = "brown", "BAP1-like" = "blue", "Other" = "gray70")


# Inputs ####
meta  <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"), show_col_types = FALSE)
calls <- readRDS(here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>% as_tibble()
gs    <- meta %>% filter(type == "Tumor", !is.na(VHL)) %>%
  transmute(sampleID, cohort,
            BAP1_PBRM1 = factor(case_when(BAP1 == "Alt" & PBRM1 == "Alt" ~ "DM",
                                          BAP1 == "Alt"                  ~ "BAP1",
                                          PBRM1 == "Alt"                 ~ "PBRM1",
                                          TRUE                           ~ "WT"), levels = c("BAP1", "PBRM1", "DM", "WT")))


# Panels A-B ####
d <- gs %>% left_join(calls, by = "sampleID") %>% first_tcga_sample() %>%
  mutate(TS         = factor(replace_na(TS, "Other"), levels = names(ts.cols)),
         Trajectory = factor(replace_na(Trajectory, "Other"), levels = names(traj.cols)))
cat("Sequenced tumors:", nrow(d), "\n"); print(table(d$cohort))
bars <- list(A = stack_bar(d, "BAP1_PBRM1", "TS", ts.cols, "Transcriptomic\nstage"),
             B = stack_bar(d, "BAP1_PBRM1", "Trajectory", traj.cols, "Trajectory"))
cat("\nChi-square p:\n"); print(map_dbl(bars, "p"))
write_csv(map_dfr(bars, ~ .x$counts %>% rename(level = 1, call = 2) %>% mutate(across(c(level, call), as.character))),
          here(output.path, "figS14AB_counts.csv"))


# TCGA OS frame ####
tcga <- meta %>% filter(cohort == "TCGA", type == "Tumor") %>%
  arrange(sampleID) %>% distinct(ptID, .keep_all = TRUE) %>%
  left_join(calls, by = "sampleID") %>%
  filter(!is.na(OS), !is.na(OS.time)) %>%
  mutate(TS    = factor(replace_na(TS, "Other"), levels = names(ts.cols)),
         Stage = factor(Stage, levels = paste("Stage", c("I", "II", "III", "IV"))),
         Grade = factor(recode(Grade, G1 = "G1-2", G2 = "G1-2"), levels = c("G1-2", "G3", "G4")))
cat("\nTCGA patients with OS:", nrow(tcga), "\n")

sets <- list(C = tcga %>% filter(PBRM1 == "Alt", BAP1 == "Wt"),
             D = tcga %>% filter(BAP1 == "Wt", PBRM1 == "Wt"))
set.names <- c(C = "PBRM1-mutant", D = "BAP1/PBRM1 wild-type")

km_ts <- function(x, nm) {
  hr <- cox_hr_lines(x, "OS.time", "OS", "TS", drop = "Other")
  xa <- x %>% filter(TS != "Other") %>% mutate(TS = droplevels(TS)) %>% drop_na(Stage, Grade)
  sa <- summary(coxph(Surv(OS.time, OS) ~ TS + Stage + Grade, data = xa))
  late <- sa$conf.int["TSLate", ]
  ann <- paste(c(logrank_p(x, "OS.time", "OS", "TS"), sprintf("%d deaths / %d patients", sum(x$OS), nrow(x))), collapse = "\n")
  list(plot = km_panel(x, "OS.time", "OS", "TS", ts.cols, "Overall survival (mo)", label = ann, xmax = 120,
                       legend.title = set.names[[nm]]),
       cox = attr(hr, "table") %>% mutate(model = "Unadjusted") %>%
         bind_rows(tibble(term = "Late", reference = "Early", n = nrow(xa), events = sum(xa$OS), HR = late[1], low = late[3],
                          high = late[4], p.value = sa$coefficients["TSLate", 5], model = "Stage + grade")))
}
kms <- imap(sets, km_ts)
cox <- imap_dfr(kms, ~ .x$cox %>% mutate(panel = .y, set = set.names[[.y]], .before = 1))
cat("\nCox HRs behind the KM panels:\n"); print(cox %>% mutate(across(c(HR, low, high), ~ round(.x, 2)), p.value = signif(p.value, 2)), width = Inf)
write_csv(cox, here(output.path, "figS14CD_cox.csv"))

saveRDS(c(map(bars, "plot"), map(kms, "plot")), here(output.path, "FigS14_panels.rds"))

sessionInfo()

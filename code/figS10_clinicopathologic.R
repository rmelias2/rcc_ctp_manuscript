#' ---
#' title: Figure S10 — Transcriptomic stage, trajectory and clinicopathologic features
#' author: Roy Elias
#' date: 2026-11-10
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Each bar panel shows TS then trajectory. TCGA-KIRC is one sample per patient.
#'   A  Grade (TCGA; G1-2, G3, G4)        B  AJCC stage (TCGA)
#'   C  Sarcomatoid features, TCGA (data/TCGA/metadata_sarc_study.xlsx lists the sarcomatoid/rhabdoid
#'      cases; patients not listed are counted as not sarcomatoid) and IM151 (clinical file)
#'   D  IMDC risk group (IM151)
#'   E  TCGA overall survival by TS    F  IM151 PFS by TS    G  JR101 PFS by TS (both arms)
#' Bars: chi-square test. KM: log-rank test; Cox HR vs Early. Numbers behind every panel are written
#' to CSV. Panels are assembled in figS10.R.

library(here)
library(tidyverse)
library(survival)
library(ggsurvfit)
library(scales)

here::i_am("code/figS10_clinicopathologic.R")
output.path <- here("output/figS10/figS10_clinicopathologic")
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
sarc.tcga  <- readxl::read_excel(here("data/TCGA/metadata_sarc_study.xlsx")) %>% filter(`Study ID` == "kirc_tcga", sarcomatoid == 1) %>% pull(`Patient ID`)
sarc.im151 <- read_csv(here("data/IM151/IMmotion151_clinical_anon_20201106.csv"), skip = 3, show_col_types = FALSE) %>%
  transmute(sampleID = RNASEQ_SAMPLE_ID, Sarcomatoid = recode(SARCOMATOID, no = "No", yes = "Yes"))

d <- meta %>% filter(type == "Tumor") %>% first_tcga_sample() %>% left_join(calls, by = "sampleID") %>% left_join(sarc.im151, by = "sampleID") %>%
  mutate(TS          = factor(replace_na(TS, "Other"), levels = names(ts.cols)),
         Trajectory  = factor(replace_na(Trajectory, "Other"), levels = names(traj.cols)),
         Stage       = factor(Stage, levels = paste("Stage", c("I", "II", "III", "IV")), labels = c("I", "II", "III", "IV")),
         Grade       = factor(recode(Grade, G1 = "G1-2", G2 = "G1-2"), levels = c("G1-2", "G3", "G4")),
         Sarcomatoid = factor(if_else(cohort == "TCGA", if_else(ptID %in% sarc.tcga, "Yes", "No"), Sarcomatoid), levels = c("No", "Yes")),
         IMDC        = factor(IMDC_RISK_SCORE, levels = c("Favorable", "Intermediate", "Poor"), labels = c("Fav", "Int", "Poor")))
tcga <- filter(d, cohort == "TCGA"); im151 <- filter(d, cohort == "IM151"); jr101 <- filter(d, cohort == "JR101")
cat("Tumors by cohort:\n"); print(table(d$cohort))
cat("TCGA sarcomatoid cases listed:", length(sarc.tcga), "| in cohort:", sum(tcga$Sarcomatoid == "Yes"), "\n")
cat("Sarcomatoid:\n"); print(table(d$cohort, d$Sarcomatoid, useNA = "ifany"))
stopifnot(!anyDuplicated(tcga$ptID), nrow(im151) == 823, nrow(jr101) == 726)


# Stacked bars ####
sets <- list(A = list(d = tcga, x = "Grade", xlab = "Grade"), B = list(d = tcga, x = "Stage", xlab = "AJCC stage"),
             C.TCGA = list(d = tcga, x = "Sarcomatoid", xlab = "Sarcomatoid\nTCGA"), C.IM151 = list(d = im151, x = "Sarcomatoid", xlab = "Sarcomatoid\nIM151"),
             D = list(d = im151, x = "IMDC", xlab = "IMDC risk\nIM151"))
bars <- imap(sets, function(s, k) {
  b <- list(TS = stack_bar(s$d, s$x, "TS", ts.cols, "Transcriptomic stage", bar.width = 0.9, dark.labels = c("Intermediate", "Other"), y.top = 1.25),
            Trajectory = stack_bar(s$d, s$x, "Trajectory", traj.cols, "Trajectory", bar.width = 0.9, dark.labels = "Other", y.top = 1.25))
  map(b, ~ { .x$plot <- .x$plot + labs(x = s$xlab); .x$counts <- .x$counts %>% rename(level = 1, call = 2) %>%
    mutate(across(c(level, call), as.character), panel = paste(k, panel), p.chisq = .x$p); .x })
})
counts <- map_dfr(bars, ~ map_dfr(.x, "counts"))
cat("\nChi-square p:\n"); print(counts %>% distinct(panel, p.chisq) %>% mutate(n = map_int(panel, ~ sum(counts$n[counts$panel == .x]))), n = Inf)
write_csv(counts, here(output.path, "figS10AD_counts.csv"))


# KM panels ####
km_set <- function(x, time, event, xlab, xmax, x.by) {
  x <- x %>% filter(!is.na(.data[[time]]), !is.na(.data[[event]])) %>% mutate(.ev = as.integer(.data[[event]]))
  hr <- attr(cox_hr_lines(x, time, ".ev", "TS", drop = "Other"), "table")
  ann <- paste(c(logrank_p(x, time, ".ev", "TS"), sprintf("%d events / %d patients", sum(x$.ev), nrow(x)),
                 sprintf("%s HR %.2f (%.2f-%.2f)", recode(hr$term, Intermediate = "Int."), hr$HR, hr$low, hr$high)), collapse = "\n")
  list(plot = km_panel(x, time, ".ev", "TS", ts.cols, xlab, label = ann, label.x = xmax, label.y = 1.6, label.hjust = 1, label.vjust = 1,
                       xmax = xmax, x.by = x.by, x.lo = -xmax / 7.5, y.max = 1.6, legend.nrow = 2, risktable.height = 0.25),
       cox = hr %>% mutate(logrank = logrank_p(x, time, ".ev", "TS"), n.all = nrow(x), events.all = sum(x$.ev)))
}
kms <- list(E = km_set(tcga, "OS.time", "OS", "Overall survival (mo)", xmax = 120, x.by = 40),
            F = km_set(im151, "PFS_MONTHS", "PFS_CENSOR", "PFS (mo)", xmax = 30, x.by = 10),
            G = km_set(jr101, "PFS_MONTHS", "PFS_CENSOR", "PFS (mo)", xmax = 30, x.by = 10))
cox <- imap_dfr(kms, ~ .x$cox %>% mutate(panel = .y, .before = 1))
cat("\nCox HRs behind the KM panels:\n"); print(cox %>% mutate(across(c(HR, low, high), ~ round(.x, 2)), p.value = signif(p.value, 2)), width = Inf)
write_csv(cox, here(output.path, "figS10EG_cox.csv"))

saveRDS(list(bars = map(bars, ~ map(.x, "plot")), kms = map(kms, "plot")), here(output.path, "FigS10_panels.rds"))

sessionInfo()

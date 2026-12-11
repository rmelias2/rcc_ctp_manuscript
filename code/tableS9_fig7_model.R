#' ---
#' title: Table S9 — Treatment-interaction model of Figure 7
#' author: Roy Elias
#' date: 2026-11-12
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' PFS ~ Arm x (TS + TME-Endo + TME-Tcell), one Cox model per trial (fig7_tme_treatment.R):
#' within-arm HRs, interaction ratios and the Arm term.

library(here)
library(tidyverse)
library(flextable)
library(officer)

here::i_am("code/tableS9_fig7_model.R")
output.path <- here("output/tableS9_fig7_model")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/word_table.R"))


# Inputs ####
res <- read_csv(here("output/fig7/fig7_tme_treatment/fig7A_model_HRs.csv"), show_col_types = FALSE)
arm <- read_csv(here("output/fig7/fig7_tme_treatment/fig7A_arm_term.csv"), show_col_types = FALSE)
trials <- c("IM151", "JR101", "IM150")
trial.names <- c(IM151 = "IMmotion151", JR101 = "JAVELIN Renal 101", IM150 = "IMmotion150")
fp <- function(p) if_else(p < 0.001, "<0.001", sprintf("%.3f", p))
ci <- function(h, l, u) sprintf("%.2f (%.2f, %.2f)", h, l, u)


# Table ####
tab <- res %>%
  transmute(trial = factor(trial, trials), n, events, label, arm, hr = ci(HR, low, high), int = ci(int.ratio, int.low, int.high), int.p = fp(int.p)) %>%
  pivot_wider(names_from = arm, values_from = hr) %>%
  bind_rows(arm %>% transmute(trial = factor(trial, trials), label = "IO + VEGF vs sunitinib (reference profile)", int = ci(HR, low, high), int.p = fp(p.value))) %>%
  group_by(trial) %>% fill(n, events) %>% ungroup() %>% arrange(trial) %>%
  transmute(section = sprintf("%s PFS (n = %d, %d events)", trial.names[as.character(trial)], n, events), Term = label,
            `HR (95% CI), sunitinib` = replace_na(Sunitinib, ""), `HR (95% CI), IO + VEGF` = replace_na(`IO + VEGF`, ""),
            `Interaction ratio (95% CI)` = int, `p-value` = int.p)
stopifnot(nrow(tab) == 18)
print(tab, n = Inf, width = Inf)
write_csv(tab, here(output.path, "tableS9_fig7_model.csv"))

doc <- read_docx() %>% word_heading("Table S9. Cox models of PFS by arm, transcriptomic stage and TME program utilization", size = 11) %>%
  body_add_flextable(section_table(tab, size = 8))
print(doc, target = here(output.path, "tableS9_fig7_model.docx"))

sessionInfo()

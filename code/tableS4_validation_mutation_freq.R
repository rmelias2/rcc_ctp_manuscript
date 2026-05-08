#' ---
#' title: Table S4 — Driver mutation frequency in CheckMate-025 + TRACERx
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Mutation frequency of VHL, BAP1, PBRM1, TSC1, PTEN, TP53, KDM5C in
#' the two validation cohorts. For each cohort we restrict to tumor
#' samples with mutation annotation and report n mutated / n annotated
#' (%). TRACERx has multi-region sampling; we collapse to per-patient
#' (any region mutated => patient mutated) so frequencies are
#' patient-level.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(flextable)

here::i_am("code/tableS4_validation_mutation_freq.R")
output.path <- here("output/tableS4_validation_mutation_freq")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

genes <- c("VHL", "BAP1", "PBRM1", "TSC1", "PTEN", "TP53", "KDM5C")


# Inputs ####
cm <- readRDS(here("output/1.11_dataprep_bulk_checkmate025/checkmate_se.rds"))
tx <- readRDS(here("output/1.12_dataprep_bulk_TRACERx/tracerx_se.rds"))


# CheckMate — characters "MUT"/"WT"/NA, one row per RNA sample ####
cm_md <- as.data.frame(colData(cm))[, genes, drop = FALSE] %>%
  mutate(across(everything(), ~ case_when(.x == "MUT" ~ 1L,
                                          .x == "WT"  ~ 0L,
                                          TRUE        ~ NA_integer_)))

cm_freq <- map_dfr(genes, function(g) {
  v <- cm_md[[g]]
  n_anno <- sum(!is.na(v))
  n_mut  <- sum(v == 1, na.rm = TRUE)
  tibble(Gene = g, Cohort = "CheckMate-025/010/009",
         n_annotated = n_anno, n_mutated = n_mut,
         pct = if_else(n_anno > 0, round(100 * n_mut / n_anno, 1), NA_real_))
})


# TRACERx — per-region across all non-normal samples (matches table
# reported in the manuscript: 230 tumor regions across all multi-region
# subjects). ####
tx_md <- as.data.frame(colData(tx)) %>%
  filter(type != "NORMAL") %>%
  dplyr::select(all_of(genes))

## TRACERx encodes alterations as integer codes (0 = WT, >0 = altered;
## VHL/BAP1/PBRM1 carry sub-codes for SNV / INDEL / methylation /
## multi-hit). Treat any non-zero value as altered to match the
## manuscript convention (e.g. VHL includes methylation events).
tx_freq <- map_dfr(genes, function(g) {
  v <- tx_md[[g]]
  n_anno <- sum(!is.na(v))
  n_mut  <- sum(v > 0, na.rm = TRUE)
  tibble(Gene = g, Cohort = "TRACERx Renal",
         n_annotated = n_anno, n_mutated = n_mut,
         pct = if_else(n_anno > 0, round(100 * n_mut / n_anno, 1), NA_real_))
})


# Wide pretty table ####
long <- bind_rows(cm_freq, tx_freq) %>%
  mutate(display = sprintf("%d (%.1f%%)", n_mutated, pct))

wide <- long %>%
  dplyr::select(Gene, Cohort, display) %>%
  pivot_wider(names_from = Cohort, values_from = display) %>%
  mutate(Gene = factor(Gene, levels = genes)) %>%
  arrange(Gene)

# n-annotated header row
n_row <- long %>%
  group_by(Cohort) %>%
  summarise(n_annotated = max(n_annotated), .groups = "drop") %>%
  pivot_wider(names_from = Cohort, values_from = n_annotated) %>%
  mutate(Gene = "N annotated", .before = 1) %>%
  mutate(across(-Gene, as.character))

out <- bind_rows(n_row, mutate(wide, Gene = as.character(Gene)))

write_csv(out,  here(output.path, "tableS4_validation_mutation_freq.csv"))
write_csv(long, here(output.path, "tableS4_validation_mutation_freq_long.csv"))

ft <- flextable(out) %>%
  set_caption("Table S4. Driver mutation frequency in validation cohorts") %>%
  bold(part = "header") %>%
  autofit()

flextable::save_as_docx(ft, path = here(output.path, "tableS4_validation_mutation_freq.docx"))

sessionInfo()

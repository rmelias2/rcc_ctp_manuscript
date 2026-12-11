#' ---
#' title: Table S5 — Driver alteration frequency across bulk cohorts
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Frequency of driver alterations, CDKN2A loss and TFE3/TFEB fusion in TCGA-KIRC (one sample per
#' patient), IM151, JR101 (1.05), CheckMate 009/010/025 and TRACERx Renal (1.14; per tumor region).
#' Each cell is n altered / n annotated (%); blank where the cohort has no call.

library(here)
library(tidyverse)
library(flextable)

here::i_am("code/tableS5_validation_mutation_freq.R")
output.path <- here("output/tableS5_validation_mutation_freq")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)
source(here("code/functions/word_table.R"))
source(here("code/functions/first_tcga_sample.R"))

genes <- c("VHL", "PBRM1", "BAP1", "SETD2", "KDM5C", "TSC1", "PTEN", "TP53", "NF2", "CDKN2A", "TFE3_TFEB_fusion")
cohorts <- c("TCGA-KIRC", "IM151", "JR101", "CheckMate", "TRACERx")


# Inputs ####
disc_mut <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
val_mut  <- readRDS(here("output/1.14_dataprep_bulk_validation_mutation/validation_mut_mat.rds"))
meta     <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"), show_col_types = FALSE)

samples <- tibble(sampleID = colnames(disc_mut)) %>% left_join(select(meta, sampleID, cohort), by = "sampleID") %>% first_tcga_sample()
stopifnot(!anyNA(samples$cohort))
print(table(samples$cohort))

## TRACERx is per tumor region; normal regions are NA for every gene
mats <- c(map(c(`TCGA-KIRC` = "TCGA", IM151 = "IM151", JR101 = "JR101"), ~ disc_mut[, samples$sampleID[samples$cohort == .x]]),
          list(CheckMate = val_mut$CheckMate, TRACERx = val_mut$TRACERx))
print(map(mats, ncol))


# Frequencies ####
long <- imap_dfr(mats, function(m, co) map_dfr(genes, function(g) {
  v <- if (g %in% rownames(m)) m[g, ] else NA
  tibble(Gene = g, Cohort = co, n_annotated = sum(!is.na(v)), n_altered = sum(v == "Alt", na.rm = TRUE))
})) %>%
  mutate(pct = 100 * n_altered / n_annotated,
         display = if_else(n_annotated > 0, sprintf("%d/%d (%.1f%%)", n_altered, n_annotated, pct), ""))
write_csv(long, here(output.path, "tableS5_alteration_freq.csv"))

out <- long %>% select(Gene, Cohort, display) %>% pivot_wider(names_from = Cohort, values_from = display) %>%
  mutate(Gene = recode(Gene, CDKN2A = "CDKN2A loss", TFE3_TFEB_fusion = "TFE3/TFEB fusion")) %>%
  select(Gene, all_of(cohorts))


# Word table ####
ft <- flextable(out) %>% bold(part = "header") %>% italic(i = 1:9, j = 1) %>% align(j = -1, align = "center", part = "all") %>%
  add_footer_lines(c("Values are n altered / n annotated (%); blank, not assessed. TCGA-KIRC, one tumor per patient; TRACERx Renal, per tumor region.",
                     "Mutation calls: TCGA-KIRC, MAF; IM151, any FoundationOne alteration (short variant, truncation, loss, rearrangement); JR101, CheckMate and TRACERx Renal, as provided by each study.",
                     "CDKN2A loss is defined differently by cohort and is not directly comparable: TCGA-KIRC, gene-level copy number \u2264 1; IM151, any FoundationOne CDKN2A alteration; CheckMate, 9p21.3 deletion; TRACERx Renal, 9p loss.",
                     "TFE3/TFEB fusion: TCGA-KIRC, tRCC cases in the TCGA tRCC study; IM151, clinical TFE3/TFEB fusion call.",
                     "CheckMate, CheckMate 009/010/025; IM151, IMmotion151; JR101, JAVELIN Renal 101; tRCC, translocation RCC.")) %>%
  word_table(size = 8)
ft <- fontsize(ft, size = 7, part = "footer")

doc <- officer::read_docx()
doc <- word_heading(doc, "Table S5. Driver alteration frequency across bulk cohorts") %>% body_add_flextable(ft)
print(doc, target = here(output.path, "tableS5_validation_mutation_freq.docx"))

sessionInfo()

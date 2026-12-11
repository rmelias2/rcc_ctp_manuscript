#' ---
#' title: UTSW PDX (Tumorgraft) sample metadata
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Sample metadata for the UTSW tumorgraft RNA-seq samples (normal kidney N,
#' tumor T, tumorgraft TG): patient, sample type and reviewed histology.
#' CTPscores for these samples are read in 3.02.
#' Raw input (data/utsw_tg/utsw_tg_rnaseq_data/):
#'   - pdx_metadata.041721.csv  — per-sample metadata (PtID, type, rev_hist)
#' Source: supplementary materials of Elias et al., "A renal cell
#' carcinoma tumorgraft platform to advance precision medicine,"
#' Cell Rep 37:110055 (2021). PMID 34818533.
#'   https://pubmed.ncbi.nlm.nih.gov/34818533/
#'   doi: 10.1016/j.celrep.2021.110055
#' Output:
#'   - tg_meta.rds  one row per sample (group = Normal / Tumor / Tumorgraft;
#'                  subtype = ccRCC / nccRCC)

library(here)
library(tidyverse)

here::i_am("code/1.07_dataprep_pdx_utsw_tg.R")
output.path <- here("output/1.07_dataprep_pdx_utsw_tg")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Sample metadata ####
meta <- read_csv(here("data/utsw_tg/utsw_tg_rnaseq_data/pdx_metadata.041721.csv"), show_col_types = FALSE) %>%
  mutate(group   = recode(type, N = "Normal", T = "Tumor", TG = "Tumorgraft"),
         subtype = if_else(rev_hist == "ccRCC", "ccRCC", "nccRCC")) %>%
  as.data.frame()
stopifnot(!anyDuplicated(meta$sample_label), !anyNA(meta$sample_label))
cat("Samples:", nrow(meta), "\n")
print(count(meta, group))

saveRDS(meta, here(output.path, "tg_meta.rds"))


sessionInfo()

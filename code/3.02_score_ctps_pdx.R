#' ---
#' title: PDX (Tumorgraft) CTP scoring + z-normalization
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' PDX CTPscores as provided by UTSW (data/utsw_tg/Score_data_10262026.csv,
#' rC3TP run on all N/T/TG RNA-seq samples), restricted to patients with a
#' PDX (TG + matched T + N). Utilization is called from these z-scores with
#' rC3TP::ctp_util (one-sided p, BH across CTPs within sample, < 0.05).
#' Output:
#'   - pdx_zscores.rds  CTP × sample z-score matrix
#'   - pdx_util.rds     CTP × sample utilization calls

library(here)
library(tidyverse)
library(rC3TP)

here::i_am("code/3.02_score_ctps_pdx.R")
output.path <- here("output/3.02_score_ctps_pdx")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
meta <- readRDS(here("output/1.07_dataprep_pdx_utsw_tg/tg_meta.rds"))
utsw <- read_csv(here("data/utsw_tg/Score_data_10262026.csv"), show_col_types = FALSE)

md.all <- meta %>% filter(PtID %in% PtID[type == "TG"])
print(dplyr::count(md.all, type))


# UTSW CTP scores, matched to sample_label ####
utsw$sample_label <- md.all$sample_label[match(utsw$sampleID, md.all$Tumor_Sample_Barcode_rna)]
utsw <- utsw %>% filter(!is.na(sample_label))
stopifnot(setequal(utsw$sample_label, md.all$sample_label))
zscores <- t(as.matrix(utsw[match(md.all$sample_label, utsw$sample_label), names(ctp_weights)]))
colnames(zscores) <- md.all$sample_label
cat("Samples scored:", ncol(zscores), "\n")


# Save ####
saveRDS(zscores,             here(output.path, "pdx_zscores.rds"))
saveRDS(ctp_util(zscores),   here(output.path, "pdx_util.rds"))

sessionInfo()

#' ---
#' title: Apply CTP scoring to CheckMate 009/010/025 (Braun pooled)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Score CheckMate samples on the 17 CTPs using `rC3TP::ctp_zscore` over
#' the ComBat-corrected log2(UQ-TPM) expression matrix. The package's
#' `ctp_zscore` builds a CheckMate-specific gene-wise permuted null
#' (10 reps, seed = 1) — identical algorithm to the original
#' code/10.8_CM025_CTP_Mut_Cor.R, with the seed fixed for full
#' reproducibility.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(rC3TP)

here::i_am("code/3.05_score_ctps_checkmate.R")
output.path <- here("output/3.05_score_ctps_checkmate")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se  <- readRDS(here("output/1.11_dataprep_bulk_checkmate025/checkmate_se.rds"))
mat <- as.matrix(assays(se)[["bclog2tpm"]])


# Score + per-cohort null + z-normalize (single call) ####
raw_scores <- ctp_score(mat, weights = ctp_weights)
zscores    <- ctp_zscore(mat, weights = ctp_weights, n_perm = 10, seed = 1)
null_params <- attr(zscores, "null_params")


# Save ####
saveRDS(raw_scores, here(output.path, "checkmate_raw_scores.rds"))
saveRDS(zscores,    here(output.path, "checkmate_zscores.rds"))
write.csv(null_params,
          here(output.path, "checkmate_null_params.csv"),
          row.names = FALSE)

sessionInfo()

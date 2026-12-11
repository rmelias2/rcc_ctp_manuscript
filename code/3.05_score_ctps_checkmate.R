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
#' Score CheckMate samples on the 17 CTPs using `rC3TP::run_ctp` over
#' the ComBat-corrected log2(UQ-TPM) expression matrix. 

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
output <- run_ctp(mat, weights = ctp_weights,
                  alpha = 0.05, mode = "stringent",
                  n_perm = 30, seed = 1, verbose = FALSE)
zscores     <- output$CTPscores


# Save ####
saveRDS(zscores,    here(output.path, "checkmate_zscores.rds"))

sessionInfo()

#' ---
#' title: Apply CTP scoring to TRACERx Renal multi-region cohort
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Score every TRACERx sample (including normals) on the 17 CTPs via
#' `rC3TP::run_ctp(mode = "stringent", alpha = 0.05, n_perm = 30, seed = 1)`.
#' Outputs (using the package's slot names):
#'   - CTPscores   (CTP × sample, gene-wise permuted-null normalized z)
#'   - calls       (sample × {CTPmax, TS, Trajectory})
#'
#' Note: normals are kept in `mat` so the per-CTP null is built across
#' the full sample set.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(rC3TP)

here::i_am("code/3.06_score_ctps_tracerx.R")
output.path <- here("output/3.06_score_ctps_tracerx")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se  <- readRDS(here("output/1.12_dataprep_bulk_TRACERx/tracerx_se.rds"))
mat <- as.matrix(assays(se)[["log2tpm"]])


# Score (single seeded call) ####
output <- run_ctp(mat, weights = ctp_weights,
                  alpha = 0.05, mode = "stringent",
                  n_perm = 30, seed = 1, verbose = FALSE)


# Save ####
saveRDS(output$CTPscores,  here(output.path, "tracerx_zscores.rds"))
saveRDS(output$calls,      here(output.path, "tracerx_calls.rds"))

sessionInfo()

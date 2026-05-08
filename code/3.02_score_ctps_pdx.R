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
#' Score PDX samples on the 17 CTPs using the manuscript-canonical
#' `CTPscorev2` helper (NOT `rC3TP::ctp_score`), then z-normalize against
#' the bulk-cohort null parameters from `3.01_score_ctps_bulk` so PDX
#' z-scores are interpretable on the same scale as the unified-bulk
#' z-scores.
#' Output:
#'   - pdx_zscores.rds  CTP × sample z-score matrix

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(rC3TP)  # only for ctp_weights reference list

source(here("code/functions/CTPscore.R"))

here::i_am("code/3.02_score_ctps_pdx.R")
output.path <- here("output/3.02_score_ctps_pdx")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se  <- readRDS(here("output/1.07_dataprep_pdx_utsw_tg/tg_se.rds"))
mat <- assays(se)[["log2tpm"]]

null_params <- read.csv(here("output/3.01_score_ctps_bulk/CTP_null_params.csv"))


# Raw CTP scores (manuscript-canonical CTPscorev2) ####
raw_scores <- CTPscorev2(CTP.marker.gene.list = ctp_weights, mat = mat)


# Z-normalize against bulk null ####
mu  <- setNames(null_params$null_mean, null_params$ctp)[rownames(raw_scores)]
sdv <- setNames(null_params$null_sd,   null_params$ctp)[rownames(raw_scores)]
zscores <- (raw_scores - mu) / sdv


# Save ####
saveRDS(raw_scores, here(output.path, "pdx_raw_scores.rds"))
saveRDS(zscores,    here(output.path, "pdx_zscores.rds"))

sessionInfo()

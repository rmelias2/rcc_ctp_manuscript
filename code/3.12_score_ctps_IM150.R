#' ---
#' title: Score CTPs — IMmotion150
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' rC3TP::run_ctp on IMmotion150 with its own gene-wise permuted null, same settings as 3.01
#' (n_perm = 30, seed = 1, alpha = 0.05, stringent). The matrix is restricted to the CTP weight
#' genes before scoring, as in the hold-out scoring that IM150 results were first reported from.
#' Outputs mirror 3.01: CTP_zscores / CTP_util / CTP_calls (.rds) + null parameters.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(rC3TP)

here::i_am("code/3.12_score_ctps_IM150.R")
output.path <- here("output/3.12_score_ctps_IM150")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("output/1.15_dataprep_bulk_IM150/im150_se.rds"))
weight.genes <- unique(unlist(map(ctp_weights, rownames)))
mat <- assay(se, "log2tpm")[rownames(se) %in% weight.genes, ]
cat("Weight genes present:", nrow(mat), "/", length(weight.genes), "| samples:", ncol(mat), "\n")


# Score ####
res <- run_ctp(mat, weights = ctp_weights, n_perm = 30, seed = 1, alpha = 0.05,
               mode = "stringent", verbose = FALSE)
zscores <- res$CTPscores; attr(zscores, "null_params") <- NULL
stopifnot(identical(colnames(zscores), colnames(se)))
print(table(TS = res$calls$TS, useNA = "ifany"))

saveRDS(zscores,   here(output.path, "CTP_zscores.rds"))
saveRDS(res$CTPutil, here(output.path, "CTP_util.rds"))
saveRDS(res$calls, here(output.path, "CTP_calls.rds"))
write.csv(res$null_params, here(output.path, "CTP_null_params.csv"), row.names = FALSE)

sessionInfo()

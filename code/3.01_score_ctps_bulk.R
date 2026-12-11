#' ---
#' title: Compute CTP scores, z-scores, utilization, and stage / trajectory calls
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' For every sample in the unified bulk RNA-seq SE, compute the full
#' CTP scoring stack with `rC3TP::run_ctp` (stringent, alpha = 0.05,
#' n_perm = 30, seed = 1), run separately for each dataset (TCGA, IM151,
#' JR101) so each is normalized against its own null:
#'   - CTPscores    (CTP × sample, normalized to the dataset's gene-wise permuted null)
#'   - CTPutil      (CTP × sample, FDR-adjusted utilization calls)
#'   - calls        (sample × {CTPmax, TS, Trajectory})
#'   - null_params  (per-dataset, per-CTP null mean / SD / 3-SD cutoff)


library(SummarizedExperiment)
library(here)
library(tidyverse)
library(rC3TP) #https://github.com/rmelias2/rC3TP

here::i_am("code/3.01_score_ctps_bulk.R")
output.path <- here("output/3.01_score_ctps_bulk")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load unified SE and switch rownames to gene SYMBOL ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
mat <- assays(se)[["log2tpm"]]


# Score: z / utilization / calls, one seeded call per dataset ####
# Stringent mode: CTPmax = "other" for samples with no FDR-utilized RCC CTP;
# TS / Trajectory are NA in those samples.
tcga  <- run_ctp(mat[, se$cohort == "TCGA"], weights = ctp_weights,
                 n_perm = 30, seed = 1, alpha = 0.05,
                 mode = "stringent", verbose = FALSE)
im151 <- run_ctp(mat[, se$cohort == "IM151"], weights = ctp_weights,
                 n_perm = 30, seed = 1, alpha = 0.05,
                 mode = "stringent", verbose = FALSE)
jr101 <- run_ctp(mat[, se$cohort == "JR101"], weights = ctp_weights,
                 n_perm = 30, seed = 1, alpha = 0.05,
                 mode = "stringent", verbose = FALSE)

out <- list(
  CTPscores   = cbind(tcga$CTPscores, im151$CTPscores, jr101$CTPscores)[, colnames(mat)],
  CTPutil     = cbind(tcga$CTPutil, im151$CTPutil, jr101$CTPutil)[, colnames(mat)],
  calls       = rbind(tcga$calls, im151$calls, jr101$calls),
  null_params = bind_rows(TCGA = tcga$null_params, IM151 = im151$null_params,
                          JR101 = jr101$null_params, .id = "dataset")
)
out$calls <- out$calls[match(colnames(mat), out$calls$sampleID), ]
rownames(out$calls) <- out$calls$sampleID


# Save ####
zscores <- out$CTPscores
attr(zscores, "null_params") <- NULL

saveRDS(zscores,        here(output.path, "CTP_zscores.rds"))
saveRDS(out$CTPutil,    here(output.path, "CTP_util.rds"))
saveRDS(out$calls,      here(output.path, "CTP_calls.rds"))
write.csv(out$null_params, here(output.path, "CTP_null_params_by_dataset.csv"), row.names = FALSE)

sessionInfo()

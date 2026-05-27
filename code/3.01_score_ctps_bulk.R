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
#' For every tumor sample in the unified bulk RNA-seq SE, compute the full
#' CTP scoring stack with `rC3TP::run_ctp` (stringent, alpha = 0.05,
#' n_perm = 30, seed = 1):
#'   - raw_scores   (CTP × sample) weighted marker-gene sums
#'   - CTPscores    (CTP × sample, normalized to gene-wise permuted null)
#'   - CTPutil      (CTP × sample, FDR-adjusted utilization calls)
#'   - calls        (sample × {CTPmax, TS, Trajectory})
#'   - null_params  (per-CTP null mean / SD / 3-SD cutoff)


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

# Marker-gene weights as defined in 2.03 (== rC3TP::ctp_weights)
topgenes <- readRDS(here("output/2.03_define_ctps_marker_genes/ctp_topGenes.rds"))


# Score: raw / z / utilization / calls in one seeded call ####
# Stringent mode: CTPmax = "other" for samples with no FDR-utilized RCC CTP;
# TS / Trajectory are NA in those samples.
out <- run_ctp(mat, weights = topgenes,
               n_perm = 30, seed = 1, alpha = 0.05,
               mode = "stringent", verbose = FALSE)


# Save ####
# Drop the null_params attribute run_ctp attaches to the z-matrix so the
# saved object stays a plain CTP × sample matrix (null params are saved
# separately below, and re-used by 3.02 for PDX z-normalization).
zscores <- out$CTPscores
attr(zscores, "null_params") <- NULL

saveRDS(out$raw_scores, here(output.path, "CTP_raw_scores.rds"))
saveRDS(zscores,        here(output.path, "CTP_zscores.rds"))
saveRDS(out$CTPutil,    here(output.path, "CTP_util.rds"))
saveRDS(out$calls,      here(output.path, "CTP_calls.rds"))
write.csv(out$null_params, here(output.path, "CTP_null_params.csv"), row.names = FALSE)

sessionInfo()

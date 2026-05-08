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
#' For every tumor sample in the unified bulk RNA-seq SE, compute:
#'   - raw_scores   (CTP × sample) via CTPscorev2 (manuscript canonical)
#'   - zscores      (CTP × sample, normalized to gene-wise permuted null)
#'   - util         (CTP × sample, FDR-adjusted utilization calls)
#'   - calls        (sample × {CTPmax, TS, Trajectory})
#'   - null_params  (per-CTP null mean / SD / 3-SD cutoff)
#'
#' The package `rC3TP::ctp_score` is intentionally NOT used here — bulk
#' CTP scoring follows the manuscript-canonical helper `CTPscorev2`
#' verbatim (see code/functions/CTPscore.R) for byte-equivalent reproduction
#' of the discovery cohort numbers. Marker-gene weights still come from
#' `rC3TP::ctp_weights` (the 17 CTPs × top-100 reference list).

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(matrixStats)
library(rC3TP)  # only for ctp_weights reference list

source(here("code/functions/CTPscore.R"))

set.seed(1)

here::i_am("code/3.01_score_ctps_bulk.R")
output.path <- here("output/3.01_score_ctps_bulk")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load unified SE and switch rownames to gene SYMBOL ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
mat <- assays(se)[["log2tpm"]]

topgenes <- ctp_weights  # named list, each element rownames = top-100 marker genes


# Real CTP scores ####
raw_scores <- CTPscorev2(CTP.marker.gene.list = topgenes, mat = mat)


# Per-cohort gene-wise permuted null (30 reps; matches r3CTP default) ####
genewise_permutation <- function(m, reps = 30) {
  do.call(cbind, replicate(reps, t(apply(m, 1, sample)), simplify = FALSE))
}
rand_mat    <- genewise_permutation(mat, reps = 30)
null_scores <- CTPscorev2(CTP.marker.gene.list = topgenes, mat = rand_mat)

null_mean <- rowMeans(null_scores, na.rm = TRUE)
null_sd   <- rowSds(null_scores,   na.rm = TRUE)
zscores   <- (raw_scores - null_mean) / null_sd

null_params <- data.frame(
  ctp        = rownames(null_scores),
  null_mean  = null_mean,
  null_sd    = null_sd,
  cutoff_3sd = null_mean + 3 * null_sd,
  row.names  = NULL,
  stringsAsFactors = FALSE
)


# Utilization: column-wise BH-adjusted right-tail p-values, alpha = 0.05 ####
alpha    <- 0.05
p_mat    <- matrix(stats::pnorm(zscores, lower.tail = FALSE),
                   nrow = nrow(zscores), ncol = ncol(zscores),
                   dimnames = dimnames(zscores))
padj_mat <- apply(p_mat, 2, function(p) p.adjust(p, method = "BH"))
dimnames(padj_mat) <- dimnames(p_mat)
util <- (padj_mat < alpha) & (zscores > 0)
util[] <- as.integer(util)
rownames(util) <- paste0(rownames(util), "_util")


# Sample calls: CTPmax, TS, Trajectory via rC3TP::ctp_calls ####
# Stringent mode (alpha = 0.05): CTPmax = "other" for samples with no
# FDR-utilized RCC CTP; TS / Trajectory are NA in those samples.
# (CTP scoring above uses the manuscript-canonical CTPscorev2; only the
#  calls layer is delegated to the package.)
calls <- ctp_calls(zscores, util = util, alpha = 0.05, mode = "stringent")


# Save ####
saveRDS(raw_scores,  here(output.path, "CTP_raw_scores.rds"))
saveRDS(zscores,     here(output.path, "CTP_zscores.rds"))
saveRDS(util,        here(output.path, "CTP_util.rds"))
saveRDS(calls,       here(output.path, "CTP_calls.rds"))
write.csv(null_params, here(output.path, "CTP_null_params.csv"), row.names = FALSE)

sessionInfo()

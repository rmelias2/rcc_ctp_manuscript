#' ---
#' title: Merge per-cohort CoGAPS NMF factors into a unified pattern matrix
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' For each cohort (IM151, TCGA, JR101) load the per-rank CoGAPS results
#' (real and RANDOM-data) from `data/<cohort>/cogaps_tuning/`, extract the
#' Ascaled gene-loading matrix from each run, label columns
#' `<COHORT>_k<K>_P<pattern>`, cbind across runs (k = 10..25) and cohorts.
#' Outputs:
#'   - merged_A_matrices.rds       (real-data NMF factors)
#'   - rand_merged_A_matrices.rds  (permuted-data NMF factors)

library(here)
library(tidyverse)

source(here("code/functions/nmf_pull_components.R"))

here::i_am("code/2.01_define_ctps_merge_nmf_factors.R")
output.path <- here("output/2.01_define_ctps_merge_nmf_factors")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


cohorts <- c("IM151", "TCGA", "JR101")
k_range <- 10:25


load_A <- function(cohort, prefix = "") {
  dir <- here("data", cohort, "cogaps_tuning")
  pat <- sprintf("^%scogaps_nPattern_\\d+\\.rds$", prefix)
  files <- list.files(dir, pattern = pat, full.names = TRUE)
  mats <- lapply(files, function(ff) {
    k   <- as.integer(sub("^.*nPattern_(\\d+)\\.rds$", "\\1", basename(ff)))
    obj <- nmf_pull_components(readRDS(ff))
    A   <- obj$Ascaled
    colnames(A) <- paste0(cohort, "_k", k, "_P", seq_len(ncol(A)))
    A
  })
  do.call(cbind, mats)
}


# Real data ####
real_list <- lapply(cohorts, load_A, prefix = "")
MP        <- do.call(cbind, real_list)

# Permuted-data control ####
rand_list <- lapply(cohorts, load_A, prefix = "RANDOM_")
rand_MP   <- do.call(cbind, rand_list)


# Subset to k = 10..25 only ####
desired_cols <- unlist(lapply(cohorts, function(co) {
  unlist(lapply(k_range, function(k) paste0(co, "_k", k, "_P", seq_len(k))))
}))
desired_cols <- intersect(desired_cols, colnames(MP))

MP      <- MP[, desired_cols]
rand_MP <- rand_MP[, desired_cols]

cat("Real factors:    ", ncol(MP),      "\n")
cat("Permuted factors:", ncol(rand_MP), "\n")


# Save ####
saveRDS(MP,      here(output.path, "merged_A_matrices.rds"))
saveRDS(rand_MP, here(output.path, "rand_merged_A_matrices.rds"))

sessionInfo()

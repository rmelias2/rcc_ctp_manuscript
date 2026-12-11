#' ---
#' title: scRNA-seq CTP scoring (Li 2022 / Zhang 2021 / Alchahin 2022)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Score every cell in each scRNA-seq atlas on the 17 CTPs using
#' `rC3TP::run_ctp` over SCTransform-normalized expression (SCT assay,
#' `data` layer). Z-normalize against a per-dataset gene-wise permuted
#' null (10 reps). For each dataset, append CTP z-scores and utilization calls (`<CTP>_util`, BH across
#' the 17 CTPs within each cell, q < 0.05) as columns of the cell metadata and
#' save a `ctp.meta.rds` file.

library(here)
library(tidyverse)
library(Seurat)
library(rC3TP)

here::i_am("code/3.03_score_ctps_scrna.R")
output.path <- here("output/3.03_score_ctps_scrna")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Per-dataset wrapper ####
score_dataset <- function(rds_path, dataset_name) {
  message("=== ", dataset_name, " ===")

  obj <- read_rds(rds_path)
  meta <- obj@meta.data

  mat <- GetAssayData(obj, assay = "SCT", layer = "data")
  mat <- mat[rownames(mat) %in% unique(unlist(lapply(ctp_weights, rownames))), ]

  # Real scores + gene-wise permuted null (10 reps) + z-normalize
  out <- run_ctp(as.matrix(mat), weights = ctp_weights,
                 n_perm = 10, seed = 1, verbose = FALSE)

  zscores  <- out$CTPscores
  attr(zscores, "null_params") <- NULL
  util     <- as.data.frame(t(out$CTPutil) == 1)

  # Append to metadata
  cbind(meta, t(zscores), util)
}


# Run all three ####
datasets <- list(
  Li       = here("output/1.08_dataprep_scrna_li2022/Li2022_Kidney.rds"),
  Zhang    = here("output/1.09_dataprep_scrna_zhang2021/Zhang2021_Kidney.rds"),
  Alchahin = here("output/1.10_dataprep_scrna_alchahin2022/Alchahin2022_Kidney.rds")
)

for (nm in names(datasets)) {
  res <- score_dataset(datasets[[nm]], nm)
  out_dir <- file.path(output.path, nm)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  write_rds(res, file.path(out_dir, "ctp.meta.rds"))
}

sessionInfo()

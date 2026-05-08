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
#' `rC3TP::ctp_score` over Seurat-LogNormalized expression. Z-normalize
#' against a per-dataset gene-wise permuted null (10 reps). For each
#' dataset, append CTP z-scores as columns of the cell metadata and save
#' a `ctp.meta.rds` file (cell metadata + per-cell CTP z-scores).

library(here)
library(tidyverse)
library(Seurat)
library(matrixStats)
library(rC3TP)

set.seed(1)

here::i_am("code/3.03_score_ctps_scrna.R")
output.path <- here("output/3.03_score_ctps_scrna")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Per-dataset wrapper ####
score_dataset <- function(rds_path, dataset_name) {
  message("=== ", dataset_name, " ===")

  obj <- read_rds(rds_path)
  meta <- obj@meta.data

  mat <- GetAssayData(obj, assay = "RNA", layer = "data")
  mat <- mat[rownames(mat) %in% unique(unlist(lapply(ctp_weights, rownames))), ]

  # Real scores
  raw <- ctp_score(as.matrix(mat), weights = ctp_weights)

  # Gene-wise permuted null (10 reps)
  rand_mat <- do.call(cbind, replicate(10, t(apply(mat, 1, sample)), simplify = FALSE))
  null     <- ctp_score(as.matrix(rand_mat), weights = ctp_weights)

  null.mean <- rowMeans(null, na.rm = TRUE)
  null.sd   <- rowSds(null, na.rm = TRUE)

  cuttoffs <- data.frame(ctp        = rownames(null),
                         null.mean  = null.mean,
                         null.sd    = null.sd,
                         cutoff_3sd = null.mean + 3 * null.sd)

  zscores <- (raw - null.mean) / null.sd

  # Append to metadata
  meta <- cbind(meta, t(zscores))

  list(meta = meta, raw = raw, zscores = zscores, cuttoffs = cuttoffs)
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
  write_rds(res$meta,     file.path(out_dir, "ctp.meta.rds"))
  write_rds(res$raw,      file.path(out_dir, "untransformed_CTP.rds"))
  write_rds(res$zscores,  file.path(out_dir, "ctp_zscores.rds"))
  write_csv(res$cuttoffs, file.path(out_dir, "cuttoffs.csv"))
}

sessionInfo()

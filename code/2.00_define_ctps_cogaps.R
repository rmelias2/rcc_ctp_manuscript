#' ---
#' title: Per-cohort CoGAPS NMF (real and permuted data)
#' author: Roy Elias
#' date: 2024-12-23
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' CoGAPS on one cohort of the frozen top-genes SE (1.04; 7,762 genes, all
#' samples of the cohort including TCGA normals) for one number of patterns k,
#' on the real matrix and on a gene-wise permuted copy. Run on an HPC cluster as
#' a SLURM array over k:
#'   Rscript code/2.00_define_ctps_cogaps.R <TCGA | IM151 | JR101> <k>
#' CoGAPS 3.22.0, default CogapsParams except nPatterns, set.seed(123).
#' The objects 2.01 reads are
#' the original runs, frozen in data/<cohort>/cogaps_tuning/; this script is
#' not re-run for the manuscript.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(CoGAPS)

here::i_am("code/2.00_define_ctps_cogaps.R")

args   <- commandArgs(trailingOnly = TRUE)
cohort <- args[1]
k      <- as.integer(args[2])

output.path <- here("output/2.00_define_ctps_cogaps", cohort)
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Input: frozen top-genes SE, one cohort ####
counts <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
counts <- counts[, counts$cohort == cohort]
rownames(counts) <- rowData(counts)$SYMBOL
top_genes <- assays(counts)[["log2tpm"]]
cat(cohort, ":", nrow(top_genes), "genes x", ncol(top_genes), "samples; k =", k, "\n")

params <- new("CogapsParams")
params <- setParam(params, "nPatterns", k)


# Real data ####
set.seed(123)
CoGAPS_output <- CoGAPS(top_genes, params = params)
saveRDS(CoGAPS_output, here(output.path, paste0("cogaps_nPattern_", k, ".rds")))


# Gene-wise permuted data ####
set.seed(123)
random_dataset <- t(apply(top_genes, 1, function(row) sample(row)))
saveRDS(random_dataset, here(output.path, "RANDOM_matrix.rds"))

RANDOM_CoGAPS_output <- CoGAPS(random_dataset, params = params)
saveRDS(RANDOM_CoGAPS_output, here(output.path, paste0("RANDOM_cogaps_nPattern_", k, ".rds")))

sessionInfo()

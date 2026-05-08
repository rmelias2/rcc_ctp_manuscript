#' ---
#' title: Unified RNA-seq SummarizedExperiment
#' author: Roy Elias
#' date: 2023-12-19
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Combine the three per-cohort log2tpm SEs (TCGA-KIRC, IMmotion151,
#' JAVELIN Renal 101) into a single unified SummarizedExperiment on the
#' intersection of detected genes, then subset to the union of the top
#' 6,000 rowMAD genes from each cohort.
#'
#'
#' #### IMPORTANT — frozen-output policy ####
#' Running this script may produce slightly different results over time as
#' the current Bioconductor stack (`org.Hs.eg.db`, `clusterProfiler::bitr`)
#' may be updated ultering gene conversions. This script runs on Cached results.
#' `code/01.0_unified_dataset_prep.R`. At the end of the script we **overwrite** the
#' two saved SE files with frozen artifacts copied from the original
#' run (`data/curated/frozen_unified_se/`).

library(SummarizedExperiment)
library(matrixStats)
library(here)
library(tidyverse)

here::i_am("code/1.04_dataprep_bulk_unified_se.R")
output.path <- here("output/1.04_dataprep_bulk_unified_se")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load per-cohort SEs ####
se_files <- c(
  here("output/1.01_dataprep_bulk_TCGA/TCGA_log2tpm_se.rds"),
  here("output/1.02_dataprep_bulk_IM151/IM151_log2tpm_se.rds"),
  here("output/1.03_dataprep_bulk_JR101/JR101_log2tpm_se.rds")
)
se_list <- lapply(se_files, readRDS)


# Intersect to common genes ####
gene_lists   <- lapply(se_list, rownames)
common_genes <- Reduce(intersect, gene_lists)
length(common_genes)

se_list_subsetted <- lapply(se_list, function(se) se[common_genes, ])

assays_list    <- lapply(se_list_subsetted, function(se) assay(se, "log2tpm"))
combined_assay <- do.call(cbind, assays_list)

rowdata_new <- as.data.frame(rowData(se_list_subsetted[[1]]))
coldata_new <- bind_rows(lapply(se_list_subsetted, function(se) as.data.frame(colData(se))))
all(colnames(combined_assay) == coldata_new$sampleID)

se_merged <- SummarizedExperiment(
  assays  = list("log2tpm" = combined_assay),
  rowData = rowdata_new,
  colData = coldata_new
)


# Top-MAD gene union (6000 per cohort) ####
top.mad <- function(se.object, num) {
  rowMADs <- rowMads(assays(se.object)[["log2tpm"]])
  names(head(sort(rowMADs, decreasing = TRUE), num))
}

top.tcga <- top.mad(se_merged[, se_merged$cohort == "TCGA"],  6000)
top.jr   <- top.mad(se_merged[, se_merged$cohort == "JR101"], 6000)
top.im   <- top.mad(se_merged[, se_merged$cohort == "IM151"], 6000)

int <- GenomicRanges::union(top.tcga, top.jr)
int <- GenomicRanges::union(int, top.im)
length(int)


# Dataset label mirrors cohort ####
se_merged$dataset <- se_merged$cohort

se_merged_topgenes <- se_merged[int, ]

cat("Live rebuild — full SE:", nrow(se_merged),
    "  top-genes SE:", nrow(se_merged_topgenes), "\n")


# ---------------------------------------------------------------- #
# Frozen-output overwrite ####
# ---------------------------------------------------------------- #
# Replace the live-rebuilt outputs with the manuscript-frozen SEs so
# downstream NMF/CTP analyses use the exact rownames the CoGAPS
# factor matrices were generated against.

frozen_dir <- here("data/curated/frozen_unified_se")
fro_full   <- readRDS(file.path(frozen_dir, "log2tpm_se_unified.rds"))
fro_top    <- readRDS(file.path(frozen_dir, "log2tpm_se_unified_topgenes.rds"))

cohort_remap <- c(kirc = "TCGA", imm151 = "IM151", jav_ren_101 = "JR101")
fro_full$cohort  <- unname(cohort_remap[fro_full$cohort])
fro_top$cohort   <- unname(cohort_remap[fro_top$cohort])
# `dataset` already uses the new labels (TCGA/IM151/JR101); leave as is.

cat("Frozen SE     — full:", nrow(fro_full),
    "  top-genes:", nrow(fro_top), "\n")


# Save (frozen artifacts are the canonical outputs) ####
write_rds(fro_full, here(output.path, "log2tpm_se_unified.rds"))
write_rds(fro_top,  here(output.path, "log2tpm_se_unified_topgenes.rds"))

sessionInfo()

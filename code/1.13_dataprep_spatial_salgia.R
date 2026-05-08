#' ---
#' title: Data Prep — Salgia 2025 sarcomatoid RCC Visium spatial transcriptomics
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# 10x Visium spatial transcriptomics across 8 sarcomatoid RCC tumor
# sections. Each per-sample sub-directory under
#   data/salgia_sarcVisium_2025/Visium/<RS_ID>/
# contains the standard Space Ranger output:
#   - filtered_feature_bc_matrix.h5
#   - spatial/  (tissue images + scaling factors + spot positions)
# Source paper: Salgia et al., "Comprehensive tumor-immune profiling
# reveals mediators of paradoxical immune sensitivity in sarcomatoid
# renal cell carcinoma," Cancer Cell 43:2014-2033.e9 (2025).
# PMID 40780212.
#   https://pubmed.ncbi.nlm.nih.gov/40780212/
#   doi: 10.1016/j.ccell.2025.07.010
##########################

library(Seurat)
library(here)
library(tidyverse)
library(Matrix)
library(hdf5r)

options(future.globals.maxSize = 30 * 1e9)

here::i_am("code/1.13_dataprep_spatial_salgia.R")
output.path <- here("output/1.13_dataprep_spatial_salgia")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
base_dir <- here("data/salgia_sarcVisium_2025/Visium")
samples  <- list.files(base_dir)


# Per-sample loader + LogNormalize (for CTP scoring) + SCTransform
# (for embedding / clustering). SCT is intentionally not used as the
# scoring input because depth-corrected expression inflates
# low-abundance markers across spots and collapses the permuted-null
# distribution; keep both assays on the object so downstream scripts
# can pick the right one. ####
set.seed(1)
load_and_filter <- function(sample) {
  sobj <- Load10X_Spatial(data.dir = file.path(base_dir, sample))
  sobj <- subset(sobj, subset = nCount_Spatial > 100)
  sobj$patient_id <- sample
  sobj <- NormalizeData(sobj, assay = "Spatial", verbose = FALSE)
  sobj <- SCTransform(sobj, assay = "Spatial",
                      return.only.var.genes = FALSE, verbose = FALSE)
  RenameCells(sobj, add.cell.id = sample)
}

obj_list <- map(samples, load_and_filter)


# Merge + downstream embedding on SCT assay ####
combined_obj <- merge(x = obj_list[[1]],
                      y = obj_list[2:length(obj_list)],
                      add.cell.ids = samples)
combined_obj <- subset(combined_obj, subset = nCount_Spatial > 100)

# Collapse per-sample LogNorm layers (data.<sample>) into a single
# `data` layer on the Spatial assay so 3.09 can read one global matrix.
combined_obj <- JoinLayers(combined_obj, assay = "Spatial")

DefaultAssay(combined_obj) <- "SCT"
VariableFeatures(combined_obj) <- SelectIntegrationFeatures(obj_list, nfeatures = 3000)
combined_obj <- RunPCA(combined_obj,
                       features = VariableFeatures(combined_obj),
                       npcs     = 30)
combined_obj <- RunUMAP(combined_obj, dims = 1:30)


# Save ####
write_rds(combined_obj, here(output.path, "salgia_visium_merged.rds"))

sessionInfo()

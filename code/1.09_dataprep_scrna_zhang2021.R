#' ---
#' title: Zhang 2021 scRNA-seq Seurat object (Curated Cancer Cell Atlas)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build a Seurat object from the Curated Cancer Cell Atlas Zhang2021
#' kidney bundle (Cells.csv, Samples.csv, Genes.txt,
#' Exp_data_UMIcounts.mtx). Original UMAP coords (umap1/umap2 in
#' Cells.csv) are preserved as the `umap` reduction; re-clustering is
#' intentionally skipped. Log-normalized counts are stored for CTP
#' scoring.
#'
#' Source: Zhang et al., "Single-cell analyses of renal cell cancers
#' reveal insights into tumor microenvironment, cell of origin, and
#' therapy response," Proc Natl Acad Sci U S A 118:e2103240118 (2021).
#' PMID 34099557.
#'   https://pubmed.ncbi.nlm.nih.gov/34099557/
#'   doi: 10.1073/pnas.2103240118

library(here)
library(tidyverse)
library(Seurat)
library(Matrix)
library(readxl)

options(future.globals.maxSize = 20 * 1e9)

here::i_am("code/1.09_dataprep_scrna_zhang2021.R")
output.path <- here("output/1.09_dataprep_scrna_zhang2021")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
data_dir <- here("data/zhang2021/Data_Zhang2021_Kidney")

cell_meta   <- read_csv(here(data_dir, "Cells.csv"),  show_col_types = FALSE)
sample_meta <- read_csv(here(data_dir, "Samples.csv"), show_col_types = FALSE) %>%
  dplyr::select(-patient)

meta_combined <- cell_meta %>%
  dplyr::rename(cellID = cell_name) %>%
  left_join(sample_meta, by = "sample")


counts <- readMM(here(data_dir, "Exp_data_UMIcounts.mtx"))
genes  <- read_tsv(here(data_dir, "Genes.txt"), col_names = FALSE, show_col_types = FALSE) %>%
  pull(1)

stopifnot(length(genes) == nrow(counts),
          nrow(meta_combined) == ncol(counts))

rownames(counts) <- genes
colnames(counts) <- meta_combined$cellID

meta_df <- as.data.frame(meta_combined, row.names = "cellID", check.names = FALSE)
rownames(meta_df) <- meta_df$cellID


# Consolidated cell types ####
cell_anno <- read_excel(here("data/curated/zhang_cell_conversions.xlsx")) %>%
  dplyr::select(cell_type, cell_subtype, consolidated_celltype) %>%
  distinct()
meta_df <- left_join(meta_df, cell_anno, by = c("cell_type", "cell_subtype"))


# Build Seurat ####
obj <- CreateSeuratObject(counts = counts, meta.data = meta_df,
                          project = "Zhang2021_Kidney")

# Original UMAP as `umap` reduction
umap_mat <- as.matrix(meta_df[, c("umap1", "umap2")])
rownames(umap_mat) <- meta_df$cellID
colnames(umap_mat) <- c("umap_1", "umap_2")
obj[["umap"]] <- CreateDimReducObject(embeddings = umap_mat[colnames(obj), ],
                                      key = "umap_", assay = DefaultAssay(obj))


# Normalize ####
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)


# Save ####
write_rds(obj, here(output.path, "Zhang2021_Kidney.rds"))

sessionInfo()

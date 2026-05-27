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
#' Exp_data_UMIcounts.mtx). Published UMAP coords (umap1/umap2 in
#' Cells.csv) are read first. The UMAP used in the manuscript is
#' regenerated with the following processing (SCTransform ->
#' RunPCA -> FindNeighbors -> FindClusters -> RunUMAP, dims = 1:30) 
#' Log-normalized counts are stored for CTP scoring.
#'
#' Note - frozen UMAP
#' The manuscript coordinates are frozen in
#' `data/curated/scrna_manuscript_umap/Zhang_umap.rds` and injected after the
#' regeneration steps (for exact reproducibility)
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


# Normalize (RNA LogNorm — input for CTP scoring) ####
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)


# Generate UMAP
obj <- SCTransform(obj, verbose = TRUE)
obj <- RunPCA(obj, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, resolution = 0.5)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
DefaultAssay(obj) <- "RNA"


# Frozen manuscript UMAP overwrite ####
# Replace the regenerated embedding with the frozen manuscript coordinates.
frozen_umap <- read_rds(here("data/curated/scrna_manuscript_umap/Zhang_umap.rds"))
stopifnot(all(colnames(obj) %in% frozen_umap$cellID))
fu <- frozen_umap[match(colnames(obj), frozen_umap$cellID), ]

obj@meta.data$umap1 <- fu$umap1
obj@meta.data$umap2 <- fu$umap2

umap_mat <- as.matrix(fu[, c("umap1", "umap2")])
rownames(umap_mat) <- colnames(obj)
colnames(umap_mat) <- c("umap_1", "umap_2")
obj[["umap"]] <- CreateDimReducObject(embeddings = umap_mat,
                                      key = "umap_", assay = DefaultAssay(obj))


# Trim to RNA assay + frozen UMAP (SCT/PCA were provenance only) ####
obj <- DietSeurat(obj, assays = "RNA", dimreducs = "umap")


# Save ####
write_rds(obj, here(output.path, "Zhang2021_Kidney.rds"))

sessionInfo()

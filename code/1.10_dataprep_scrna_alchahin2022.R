#' ---
#' title: Alchahin 2022 scRNA-seq Seurat object (from Conos count matrices)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build a Seurat object from the Alchahin 2022 ccRCC scRNA-seq study.
#' Counts are extracted from the published Conos object
#' (`conos.RCC.all.rds`); the conos UMAP embedding is read first. The UMAP
#' used in the manuscript figures is then regenerated with the following
#' processing (SCTransform -> RunPCA -> FindNeighbors ->
#' FindClusters -> RunUMAP, dims = 1:30) 
#'
#' Note - frozen UMAP
#' . The manuscript coordinates are frozen in
#' `data/curated/scrna_manuscript_umap/Alchahin_umap.rds` and injected after
#' the regeneration steps (For reproducibility)
#'
#' Source: Alchahin et al., "A transcriptional metastatic signature
#' predicts survival in clear cell renal cell carcinoma,"
#' Nat Commun 13:5747 (2022). PMID 36180422.
#'   https://pubmed.ncbi.nlm.nih.gov/36180422/
#'   doi: 10.1038/s41467-022-33375-w

library(here)
library(tidyverse)
library(Seurat)
library(Matrix)
library(readxl)

options(future.globals.maxSize = 30 * 1e9)

here::i_am("code/1.10_dataprep_scrna_alchahin2022.R")
output.path <- here("output/1.10_dataprep_scrna_alchahin2022")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
cell_meta   <- read_excel(here("data/alchahin2022/cell.annotations.xlsx"))
cell_meta$sampleID <- str_extract(cell_meta$Barcode, "^[^_]+")

sample_meta      <- read_excel(here("data/curated/alchahin_annotations.xlsx"))
cell_annotations <- read_csv(here("data/curated/alchahin_cell_conversions.csv"),
                             show_col_types = FALSE)

cell_meta <- cell_meta %>%
  left_join(sample_meta, by = intersect(names(cell_meta), names(sample_meta))) %>%
  left_join(cell_annotations, by = intersect(names(cell_meta), names(cell_annotations)))


# Conos object: counts + UMAP ####
conos.obj <- readRDS(here("data/alchahin2022/conos.RCC.all.rds"))

umap_df <- as.data.frame(conos.obj$embedding)
umap_df$Barcode <- rownames(umap_df)
cell_meta <- left_join(cell_meta, umap_df, by = "Barcode")

counts_list <- lapply(names(conos.obj$samples), function(snm) {
  t(conos.obj$samples[[snm]]$counts)
})
counts <- do.call(cbind, counts_list)
counts <- Matrix(counts, sparse = TRUE)
rm(counts_list)

cell_meta <- as.data.frame(cell_meta)
rownames(cell_meta) <- cell_meta$Barcode

common <- intersect(colnames(counts), cell_meta$Barcode)
counts    <- counts[, common, drop = FALSE]
cell_meta <- cell_meta[colnames(counts), , drop = FALSE]

stopifnot(identical(colnames(counts), rownames(cell_meta)))


# Build Seurat ####
obj <- CreateSeuratObject(counts = counts, project = "Alchahin2022", meta.data = cell_meta)
DefaultAssay(obj) <- "RNA"

# Original UMAP as reduction
obj@meta.data$umap1 <- obj@meta.data$V1
obj@meta.data$umap2 <- obj@meta.data$V2
obj@meta.data$V1 <- NULL
obj@meta.data$V2 <- NULL

umap_mat <- as.matrix(obj@meta.data[, c("umap1", "umap2")])
colnames(umap_mat) <- c("umap_1", "umap_2")
obj[["umap"]] <- CreateDimReducObject(embeddings = umap_mat,
                                      key = "umap_", assay = DefaultAssay(obj))


# Normalize (RNA LogNorm — input for CTP scoring) ####
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)


# Generate UMAP —

obj <- SCTransform(obj, verbose = TRUE, conserve.memory = TRUE)
obj <- RunPCA(obj, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, resolution = 0.5)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
DefaultAssay(obj) <- "RNA"


# Frozen manuscript UMAP overwrite ####

frozen_umap <- read_rds(here("data/curated/scrna_manuscript_umap/Alchahin_umap.rds"))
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
write_rds(obj, here(output.path, "Alchahin2022_Kidney.rds"))

sessionInfo()

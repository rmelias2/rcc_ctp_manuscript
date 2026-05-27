#' ---
#' title: Li 2022 scRNA-seq Seurat object (h5ad → Seurat via hdf5r)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Load the Li 2022 ccRCC + normal-kidney scRNA-seq atlas directly from
#' h5ad using hdf5r.
#' The published h5ad embedding (`obsm/X_umap`) is read first. The UMAP used
#' in the manuscript figures is regenerated with the followin processing:
#' preprocessing (SCTransform -> RunPCA -> FindNeighbors -> FindClusters ->
#' RunUMAP, dims = 1:30).  Counts are log-normalized for CTP scoring.
#'
#' Note - frozen UMAP
#' The manuscript coordinates are frozen in
#' `data/curated/scrna_manuscript_umap/Li_umap.rds` and injected after the
#' regeneration steps (for exact reproducibility)
#'
#' Source: Li et al., "Mapping single-cell transcriptomes in the
#' intra-tumoral and associated territories of kidney cancer,"
#' Cancer Cell 40:1583-1599.e10 (2022). PMID 36423636.
#'   https://pubmed.ncbi.nlm.nih.gov/36423636/
#'   doi: 10.1016/j.ccell.2022.11.001

library(here)
library(tidyverse)
library(Seurat)
library(Matrix)
library(hdf5r)
library(readxl)

options(future.globals.maxSize = 30 * 1e9)

here::i_am("code/1.08_dataprep_scrna_li2022.R")
output.path <- here("output/1.08_dataprep_scrna_li2022")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Read h5ad directly ####
h5_path <- here("data/li2022/RCC_upload_final_raw_counts.h5ad")
f <- H5File$new(h5_path, mode = "r")

# Sparse counts (CSC: cells × genes)
data    <- f[["X/data"]][]
indices <- f[["X/indices"]][]
indptr  <- f[["X/indptr"]][]
shape   <- h5attributes(f[["X"]])$shape
n_cells <- shape[1]
n_genes <- shape[2]

# CSC: indices are row (cell) indices, indptr indexes columns (genes)
counts <- sparseMatrix(i = indices + 1L,
                       p = indptr,
                       x = data,
                       dims = c(n_cells, n_genes),
                       index1 = TRUE)
counts <- t(counts)  # genes × cells for Seurat

# Cell barcodes + gene names
cell_ids <- as.character(f[["obs/_index"]][])
gene_ids <- as.character(f[["var/_index"]][])
rownames(counts) <- gene_ids
colnames(counts) <- cell_ids

# Cell metadata (read all /obs columns)
obs_cols <- list.datasets(f[["obs"]], recursive = FALSE)
obs_cols <- setdiff(obs_cols, "_index")
md <- lapply(obs_cols, function(nm) {
  v <- f[[paste0("obs/", nm)]][]
  if (is.list(v)) v <- unlist(v)
  v
})
names(md) <- obs_cols

# Decode categorical columns (h5ad stores cats in obs/__categories/<col>)
if (f$exists("obs/__categories")) {
  cat_grp <- f[["obs/__categories"]]
  for (nm in names(cat_grp)) {
    if (nm %in% names(md)) {
      lvls <- as.character(cat_grp[[nm]][])
      idx  <- as.integer(md[[nm]]) + 1L
      md[[nm]] <- lvls[idx]
    }
  }
}

# Newer h5ad (>= 0.8) stores categoricals as groups under obs/<col>/codes + obs/<col>/categories
for (nm in obs_cols) {
  obj_path <- paste0("obs/", nm)
  if (f$exists(obj_path) && inherits(f[[obj_path]], "H5Group")) {
    grp <- f[[obj_path]]
    if (grp$exists("codes") && grp$exists("categories")) {
      lvls <- as.character(grp[["categories"]][])
      idx  <- as.integer(grp[["codes"]][]) + 1L
      md[[nm]] <- lvls[idx]
    }
  }
}

meta_df <- as.data.frame(md, stringsAsFactors = FALSE)
rownames(meta_df) <- cell_ids


# UMAP embedding ####
umap_coords <- t(f[["obsm/X_umap"]][, ])
colnames(umap_coords) <- c("umap_1", "umap_2")
rownames(umap_coords) <- cell_ids

f$close_all()

meta_df$umap1 <- umap_coords[, 1]
meta_df$umap2 <- umap_coords[, 2]


# Build Seurat ####
obj <- CreateSeuratObject(counts = counts, meta.data = meta_df,
                          project = "Li2022_Kidney")

obj[["umap"]] <- CreateDimReducObject(embeddings = umap_coords[colnames(obj), ],
                                      key = "umap_", assay = DefaultAssay(obj))


# Consolidated cell types ####
cell_conv <- read_excel(here("data/curated/Li_cell_conversions.xlsx")) %>%
  dplyr::select(broad_type, consolidated_celltype) %>%
  distinct()

md2 <- obj@meta.data %>%
  rownames_to_column("cellID") %>%
  left_join(cell_conv, by = "broad_type") %>%
  column_to_rownames("cellID")

obj@meta.data <- md2


# Normalize (RNA LogNorm — input for CTP scoring) ####
obj <- NormalizeData(obj, normalization.method = "LogNormalize", scale.factor = 10000)


# Generate UMAP 
obj <- SCTransform(obj, verbose = TRUE, conserve.memory = TRUE)
obj <- RunPCA(obj, verbose = FALSE)
obj <- FindNeighbors(obj, dims = 1:30)
obj <- FindClusters(obj, resolution = 0.5)
obj <- RunUMAP(obj, dims = 1:30, verbose = FALSE)
DefaultAssay(obj) <- "RNA"


# Frozen manuscript UMAP overwrite ####
# Replace the regenerated embedding with the frozen manuscript coordinates.

frozen_umap <- read_rds(here("data/curated/scrna_manuscript_umap/Li_umap.rds"))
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
write_rds(obj, here(output.path, "Li2022_Kidney.rds"))

sessionInfo()

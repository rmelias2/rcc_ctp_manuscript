#' ---
#' title: Apply CTP scoring to Salgia 2025 Visium spatial transcriptomics
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Score every Visium spot on the 17 CTPs via
#' `rC3TP::run_ctp(mode = "inclusive", alpha = 0.05, n_perm = 10, seed = 1)`.
#' Input: the Spatial assay's `data` layer (LogNormalize), joined across
#' samples in 1.13. SCT is intentionally not used as the scoring input
#' because its depth-corrected expression inflates low-abundance marker
#' genes across spots, which collapses the permuted-null distribution
#' and biases the downstream OR / Fisher utilization analysis. SCT is
#' retained on the object for clustering / embedding only.
#' Outputs persisted into the Seurat object's metadata:
#'   - <CTP>          : permuted-null normalized z-score (one column per CTP)
#'   - <CTP>_util     : FDR-adjusted utilization call (column-wise BH, alpha = 0.05)
#'   - CTPmax / TS / Trajectory : from `run_ctp$calls` (inclusive mode)
#'
#' Region overlay: TS / Trajectory are forced to the `region` label for any
#' spot that is not CC / Sarc / Mixed (Stroma / Necrosis), so the downstream
#' figures show those regions as their region tag rather than a CTP call.

library(Seurat)
library(here)
library(tidyverse)
library(rC3TP)

set.seed(123)

here::i_am("code/3.09_score_ctps_salgia.R")
output.path <- here("output/3.09_score_ctps_salgia")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
seurat_obj <- read_rds(here("output/1.13_dataprep_spatial_salgia/salgia_visium_merged.rds"))

region_meta <- read_rds(here("data/curated/salgia_region_meta.rds")) %>%
  mutate(cell = paste0(sample_id, "_", cell)) %>%
  dplyr::select(cell, region)

seurat_obj@meta.data <- seurat_obj@meta.data %>%
  rownames_to_column("cell") %>%
  left_join(region_meta, by = "cell") %>%
  column_to_rownames("cell")


# Pull the merged Spatial `data` slot (LogNormalize). 1.13 calls
# JoinLayers on the Spatial assay so this is already a single global
# matrix; no per-sample stitching needed. ####
DefaultAssay(seurat_obj) <- "Spatial"
mat <- as.matrix(LayerData(seurat_obj, assay = "Spatial", layer = "data"))
message("Spatial LogNorm data matrix: ", nrow(mat), " genes x ", ncol(mat), " spots")


# Score (single seeded call, inclusive mode) ####
output <- run_ctp(mat, weights = ctp_weights,
                  alpha = 0.05, mode = "inclusive",
                  n_perm = 10, seed = 123, verbose = FALSE)

stopifnot(all(colnames(output$CTPscores) == colnames(seurat_obj)))


# Add per-CTP z-scores ####
md_scores <- as.data.frame(t(output$CTPscores))
seurat_obj <- AddMetaData(seurat_obj, metadata = md_scores)


# Add per-CTP FDR utilization (alpha = 0.05) ####
md_util <- as.data.frame(t(output$CTPutil))
seurat_obj <- AddMetaData(seurat_obj, metadata = md_util)


# Merge CTPmax / TS / Trajectory from run_ctp$calls + region overlay ####
seurat_obj@meta.data <- seurat_obj@meta.data %>%
  rownames_to_column("cell") %>%
  left_join(output$calls %>% rename(cell = sampleID),
            by = "cell") %>%
  mutate(TS         = if_else(region %in% c("CC", "Sarc", "Mixed"),
                              TS, region),
         Trajectory = if_else(region %in% c("CC", "Sarc", "Mixed"),
                              Trajectory, region)) %>%
  column_to_rownames("cell")

seurat_obj$TS <- factor(seurat_obj$TS,
                        levels = c("Early", "Intermediate", "Late",
                                   "Stroma", "Necrosis", "Mixed"))


# Rename images to case_id ####
case_map <- c(
  "RS03837447" = "case7447", "RS03837448" = "case7448",
  "RS03837449" = "case7449", "RS03837450" = "case7450",
  "RS04404346" = "case4346", "RS04404348" = "case4348",
  "RS04404350" = "case4350", "RS04404352" = "case4352"
)

seurat_obj$case_id <- recode(seurat_obj$patient_id, !!!case_map)

new_img_names <- sapply(Images(seurat_obj), function(img) {
  cells_img <- rownames(GetTissueCoordinates(seurat_obj, image = img))
  pid <- unique(na.omit(seurat_obj$patient_id[cells_img]))
  if (length(pid) == 1) recode(pid, !!!case_map) else img
})
names(seurat_obj@images) <- new_img_names


# Save ####
write_rds(seurat_obj,             file.path(output.path, "salgia_visium_withCTP.rds"))
saveRDS(output$raw_scores,        file.path(output.path, "salgia_raw_scores.rds"))
saveRDS(output$CTPscores,         file.path(output.path, "salgia_zscores.rds"))
saveRDS(output$CTPutil,           file.path(output.path, "salgia_util.rds"))
saveRDS(output$calls,             file.path(output.path, "salgia_calls.rds"))
write.csv(output$null_params,
          file.path(output.path, "salgia_null_params.csv"), row.names = FALSE)

sessionInfo()

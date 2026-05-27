#' ---
#' title: CTP marker-gene aggregate-weight matrix
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Aggregate per-pattern NMF gene loadings within each Infomap community to
#' produce a gene × CTP marker-weight matrix. Decision chain (all explicit
#' here + in the sourced helper):
#'   1. Keep only multi-dataset communities (CTP == "yes" from 2.02: an
#'      Infomap community spanning > 1 cohort).
#'   2. Aggregate loadings per community via comm_agg_weights() — per-cohort
#'      rank-weighting, averaged across cohorts, top 100 genes per community.
#'   3. Drop communities 16 and 17: although technically multi-dataset, their
#'      membership was heavily skewed toward a single cohort, so they were not
#'      retained as programs. (Single-dataset communities are already removed
#'      by the CTP == "yes" filter.)
#'   4. Assign the 17 canonical CTP labels via a fixed community -> label map.
#'      Infomap numbering is deterministic (2.02 uses set.seed(123)).
#'
#' This script DEFINES the 17-CTP marker-gene weights. The resulting top-100
#' lists (`ctp_topGenes.rds`) are the exact object redistributed as
#' `rC3TP::ctp_weights`, and the aggregate-weight matrix / labels here are the
#' source of that package data. rC3TP (which also bundles the scoring,
#' trajectory, and transcriptomic-stage functions) can be accessed here:
#' https://github.com/rmelias2/rC3TP

library(here)
library(tidyverse)

source(here("code/functions/comm_agg_weights.R"))

here::i_am("code/2.03_define_ctps_marker_genes.R")
output.path <- here("output/2.03_define_ctps_marker_genes")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
MP    <- readRDS(here("output/2.01_define_ctps_merge_nmf_factors/merged_A_matrices.rds"))
nodes <- read_csv(here("output/2.02_define_ctps_infomap_graph/nodes_annotated.csv"))


# Filter to multi-dataset communities only ####
df <- nodes %>%
  mutate(comm_infomap = paste0("CTP", comm_infomap)) %>%
  filter(CTP == "yes")


# Aggregate gene weights per community ####
agg <- comm_agg_weights(df = df,
                        merged_A_matrices    = MP,
                        weight.dataset.equal = FALSE)

aggWeights <- agg$aggWeights
topGenes   <- agg$topGenes


# Map community IDs → final CTP labels (explicit) ####
# Fixed community -> label map. Communities 16 and 17 are intentionally
# omitted (multi-dataset, but membership skewed toward a single cohort — see
# header). Single-dataset communities were already removed by the
# CTP == "yes" filter above.
ctp_rename <- c(
  CTP1  = "B-RenEpi",  CTP2  = "MP-Ychr",   CTP3  = "TME-Stroma",
  CTP4  = "R1",        CTP5  = "TME-Tcell", CTP6  = "MP-Prolif",
  CTP7  = "MP-Trans",  CTP8  = "TME-Endo",  CTP9  = "R5",
  CTP10 = "R4",        CTP11 = "TME-Myelo", CTP12 = "MP-Unch",
  CTP13 = "R3",        CTP14 = "B-Epi",     CTP15 = "R6",
  CTP18 = "MP-Cilia",  CTP21 = "R2"
)
# Guard: the hardcoded map assumes 2.02's deterministic community numbering.
stopifnot(all(names(ctp_rename) %in% colnames(aggWeights)))

keep_comm   <- intersect(colnames(aggWeights), names(ctp_rename))  # preserves column order
aggWeights  <- aggWeights[, keep_comm, drop = FALSE]
colnames(aggWeights) <- ctp_rename[keep_comm]

topGenes    <- topGenes[keep_comm]
names(topGenes) <- ctp_rename[keep_comm]

# rename_map: names = final CTP label, values = community id (e.g. "CTP4")
rename_map  <- setNames(names(ctp_rename), unname(ctp_rename))


# Save ####
aggWeights.df       <- as.data.frame(aggWeights)
aggWeights.df$gene  <- rownames(aggWeights)

saveRDS(aggWeights.df, here(output.path, "ctp_aggweights.rds"))
write_csv(aggWeights.df, here(output.path, "ctp_aggweights.csv"))
saveRDS(topGenes,      here(output.path, "ctp_topGenes.rds"))
saveRDS(rename_map,    here(output.path, "ctp_rename_map.rds"))

sessionInfo()

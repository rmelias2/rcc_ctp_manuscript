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
#' Aggregate per-pattern NMF gene loadings within each Infomap community
#' to produce a gene × CTP weight matrix. Communities not represented in
#' >= 2 cohorts are dropped. Final 17 CTP labels (R1-R6, MP-*, TME-*,
#' B-RenEpi/Epi) are mapped from community IDs using the rename map
#' bundled with `rC3TP::ctp_weights`.

library(here)
library(tidyverse)
library(rC3TP)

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


# Map community IDs → final CTP labels ####
# Communities not in this map are dropped (the original drops CTP16, CTP17;
# the canonical 17-CTP namespace lives in rC3TP::ctp_weights).
ref_genes <- lapply(ctp_weights, rownames)

best_match <- function(gs, candidates) {
  best <- names(candidates)[1]
  best_overlap <- -1
  for (cid in names(candidates)) {
    o <- length(intersect(gs, candidates[[cid]]))
    if (o > best_overlap) { best_overlap <- o; best <- cid }
  }
  best
}

candidates  <- lapply(topGenes, rownames)
rename_map  <- vapply(names(ref_genes),
                      function(ctp) best_match(ref_genes[[ctp]], candidates),
                      character(1))
# rename_map: names = final CTP label, values = community id (e.g. "CTP4")

# Invert: community id → final label
inv_map     <- setNames(names(rename_map), unname(rename_map))

keep_comm   <- intersect(colnames(aggWeights), names(inv_map))
aggWeights  <- aggWeights[, keep_comm, drop = FALSE]
colnames(aggWeights) <- inv_map[keep_comm]

topGenes    <- topGenes[keep_comm]
names(topGenes) <- inv_map[keep_comm]


# Save ####
aggWeights.df       <- as.data.frame(aggWeights)
aggWeights.df$gene  <- rownames(aggWeights)

saveRDS(aggWeights.df, here(output.path, "ctp_aggweights.rds"))
write_csv(aggWeights.df, here(output.path, "ctp_aggweights.csv"))
saveRDS(topGenes,      here(output.path, "ctp_topGenes.rds"))
saveRDS(rename_map,    here(output.path, "ctp_rename_map.rds"))

sessionInfo()

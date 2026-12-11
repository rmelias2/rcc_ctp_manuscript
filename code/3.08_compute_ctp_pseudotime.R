#' ---
#' title: Pseudotime over R1-R4 + MP-Prolif via destiny DiffusionMap / DPT
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Restrict the unified bulk cohort to tumors that utilize at least one
#' of R1-R4 (per CTP utilization calls), then run `destiny::DiffusionMap`
#' on their CTP z-scores for {R1, R2, R3, R4, MP-Prolif} and compute
#' diffusion pseudotime (DPT) from the first DPT tip (the R1 extreme).
#' Saves the per-sample DCs + pseudotime (used by Fig 4 and Fig S8).

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(destiny)


set.seed(7)

here::i_am("code/3.08_compute_ctp_pseudotime.R")
output.path <- here("output/3.08_compute_ctp_pseudotime")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se   <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
se   <- se[, se$type == "Tumor"]
meta <- as.data.frame(colData(se))

zscore.ctp <- read_rds(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
rownames(zscore.ctp) <- str_replace(rownames(zscore.ctp), "-", "_")

ctp.util <- read_rds(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
rownames(ctp.util) <- sub("_util$", "", rownames(ctp.util))


# Filter to samples utilizing any of R1-R4 ####
malig.epi <- c("R1", "R2", "R3", "R4", "MP_Prolif")
ctp.mat.subset <- zscore.ctp[malig.epi, meta$sampleID]

util.df <- as.data.frame(t(ctp.util[c("R1", "R2", "R3", "R4"), meta$sampleID])) %>%
  rownames_to_column("sampleID") %>%
  rowwise() %>%
  mutate(R1_R4_util = if_else(sum(c_across(R1:R4), na.rm = TRUE) > 0,
                              "R1_R4_util", "R1_R4_off")) %>%
  ungroup()

expressing_samples <- util.df %>% filter(R1_R4_util == "R1_R4_util")


# DiffusionMap + DPT ####
X   <- t(ctp.mat.subset[, expressing_samples$sampleID])
dm  <- DiffusionMap(X, k = 300, n_eigs = 20)
dpt <- DPT(dm)

dm_df <- data.frame(
  sampleID = rownames(X),
  DC1      = eigenvectors(dm)[, 1] * 100,    # *100 for aesthetic scaling
  DC2      = eigenvectors(dm)[, 2] * 100,
  DC3      = eigenvectors(dm)[, 3] * 100
) %>% cbind(as.data.frame(X))

dm_df$DPT1 <- dpt$dpt


# Save ####
write_csv(dm_df, here(output.path, "pseudotime.csv"))

sessionInfo()

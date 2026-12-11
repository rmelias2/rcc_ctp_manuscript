#' ---
#' title: Validation cohort mutation calls (CheckMate, TRACERx)
#' author: Roy Elias
#' date: 2026-10-20
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Gene × sample Alt / Wt / NA matrices for the two validation cohorts, in
#' the same format as 1.05.
#'   - CheckMate 009/010/025: clinicogenomic columns ("MUT" = Alt, "WT" = Wt);
#'     CDKN2A = Deletion_9p21.3. NF2 is CheckMate only.
#'   - TRACERx Renal: colData integer codes (> 0 = Alt, 0 = Wt; VHL / BAP1 /
#'     PBRM1 sub-codes for SNV / indel / methylation / multi-hit); CDKN2A =
#'     loss_9p. Normal regions are NA for every gene.

library(SummarizedExperiment)
library(here)
library(tidyverse)

here::i_am("code/1.14_dataprep_bulk_validation_mutation.R")
output.path <- here("output/1.14_dataprep_bulk_validation_mutation")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

genes <- c("VHL", "BAP1", "PBRM1", "TSC1", "PTEN", "TP53", "KDM5C", "SETD2", "NF2", "CDKN2A")


# CheckMate ####
cm <- as.data.frame(colData(readRDS(here("output/1.11_dataprep_bulk_checkmate025/checkmate_se.rds")))) %>%
  dplyr::rename(CDKN2A = Deletion_9p21.3)
cm_mat <- t(as.matrix(cm[, genes]))
cm_mat[] <- ifelse(cm_mat == "MUT", "Alt", ifelse(cm_mat == "WT", "Wt", NA_character_))
colnames(cm_mat) <- cm$RNA_ID


# TRACERx ####
tx <- as.data.frame(colData(readRDS(here("output/1.12_dataprep_bulk_TRACERx/tracerx_se.rds")))) %>%
  dplyr::rename(CDKN2A = loss_9p)
tx_genes <- intersect(genes, names(tx))
tx_mat <- t(as.matrix(tx[, tx_genes]))
tx_mat <- matrix(ifelse(tx_mat > 0, "Alt", "Wt"),
                 nrow = nrow(tx_mat), dimnames = list(tx_genes, tx$sampleID))

cat("CheckMate:", ncol(cm_mat), "samples,", sum(!is.na(cm_mat["VHL", ])), "with VHL status\n")
cat("TRACERx:  ", ncol(tx_mat), "samples,", sum(!is.na(tx_mat["VHL", ])), "with VHL status\n")


# Save ####
saveRDS(list(CheckMate = cm_mat, TRACERx = tx_mat), here(output.path, "validation_mut_mat.rds"))

sessionInfo()

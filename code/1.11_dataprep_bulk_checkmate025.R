#' ---
#' title: Data Prep — CheckMate 009 / 010 / 025 (Braun pooled)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# Pooled CheckMate 009 + 010 + 025 cohorts (advanced ccRCC; nivolumab vs
# everolimus / nivolumab monotherapy).
# - cm_bc_log2_uqn.csv         — ComBat-corrected, batch-uniformized
#                                log2(upper-quartile-normalized TPM) gene ×
#                                sample expression matrix.
# - cm_clinicogenomic.csv      — per-sample clinical / demographic /
#                                response annotations + RNA / WES IDs.
# - cm_maf.csv                 — pooled MAF across all cohorts.
# - cm_bc_log2_vst_ERV.csv     — log2 VST endogenous retroviral element
#                                expression (companion file; not used in
#                                the manuscript pipeline).
# - 41591_2020_839_MOESM2_ESM.xlsx — Supplementary Table 2 from the source
#                                publication.
# Source paper: Braun et al., "Interplay of somatic alterations and
# immune infiltration modulates response to PD-1 blockade in advanced
# clear cell renal cell carcinoma," Nat Med 26:909-918 (2020).
# PMID 32472114.
#   https://pubmed.ncbi.nlm.nih.gov/32472114/
#   doi: 10.1038/s41591-020-0839-y
# RNA-seq processing pipeline (per the source paper Methods, Sec. 8):
#   STAR alignment → RSEM quantification → RNA-seqQC2 QC filters
#   (IQR(log2TPM+1) ≥ 0.5; ≥ 15,000 genes detected; strand-bias filters)
#   → upper-quartile normalization (UQ = 1000) → log2 → ComBat batch
#   correction across the 4 sequencing batches → constant offset (+21)
#   to eliminate negative post-ComBat values. The ComBat-corrected
#   matrix is what cm_bc_log2_uqn.csv stores.
##########################

library(SummarizedExperiment)
library(here)
library(tidyverse)

here::i_am("code/1.11_dataprep_bulk_checkmate025.R")
output.path <- here("output/1.11_dataprep_bulk_checkmate025")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# RNA-seq SE ####
log2vst <- read_csv(here("data/braun_checkmate025/cm_bc_log2_uqn.csv"),
                    show_col_types = FALSE)
meta    <- read_csv(here("data/braun_checkmate025/cm_clinicogenomic.csv"),
                    show_col_types = FALSE)

rna.meta <- meta %>% filter(RNA_ID %in% colnames(log2vst))
mat      <- as.matrix(log2vst[, -1])
rownames(mat) <- log2vst$gene_name
mat      <- mat[, rna.meta$RNA_ID]

se <- SummarizedExperiment(assays  = list(bclog2tpm = mat),
                           colData = rna.meta)
write_rds(se, here(output.path, "checkmate_se.rds"))


# WES MAF ####
maf <- read_csv(here("data/braun_checkmate025/cm_maf.csv"),
                show_col_types = FALSE)
write_csv(maf, here(output.path, "checkmate_maf.csv"))

sessionInfo()

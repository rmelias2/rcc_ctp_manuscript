#' ---
#' title: Unified mutation matrix across cohorts
#' author: Roy Elias
#' date: 2024-04-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build a single Alt/Wt/NA gene × sample matrix across IMmotion151,
#' TCGA-KIRC, and JAVELIN Renal 101 for a curated set of RCC genes of
#' interest. CDKN2A in TCGA is called from gene-level copy number
#' (copy number <= 1 = Alt). TFE3/TFEB fusion (row TFE3_TFEB_fusion) is
#' called from the tRCC study patient list in TCGA and from the clinical
#' TFE3_OR_TFEB_FUSION call in IM151. JR101 mutation calls are 1 = altered,
#' 0 = not altered. Validation cohorts are in 1.14.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(readxl)

here::i_am("code/1.05_dataprep_bulk_unified_mutation.R")
output.path <- here("output/1.05_dataprep_bulk_unified_mutation")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Genes of interest ####
common_genes   <- c("VHL", "BAP1", "PBRM1", "KDM5C", "TSC1", "PTEN", "TP53", "NF2", "SETD2")
imm_tcga_extra <- c("CDKN2A", "TFE3_TFEB_fusion")
final_genes    <- c(common_genes, imm_tcga_extra)


# Load unified SE (for sampleIDs) ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL


# 1) IMmotion151 ####
imm151_se <- se[, se$cohort == "IM151"]

imm_clin <- read_csv(
  here("data/IM151/IMmotion151_clinical_anon_20201106.csv"),
  skip = 3
) %>%
  dplyr::rename(sampleID = RNASEQ_SAMPLE_ID, dnaID = FMI_SAMPLE_ID)

fmi_mat <- read_csv(here("data/IM151/IMmotion151_fmi_anon_20200928.csv"))
mat_imm <- as.matrix(fmi_mat[, -1])
rownames(mat_imm) <- fmi_mat$...1

## GOI → Alt / Wt
imm_genes   <- c(common_genes, "CDKN2A")
mat_goi_imm <- mat_imm[intersect(imm_genes, rownames(mat_imm)), , drop = FALSE]
mat_goi_imm[] <- ifelse(is.na(mat_goi_imm), "Wt", "Alt")

## TFE3/TFEB fusion
fus      <- imm_clin$TFE3_OR_TFEB_FUSION
mitf_imm <- ifelse(is.na(fus), NA_character_, ifelse(fus, "Alt", "Wt"))

final_imm <- matrix(
  NA_character_,
  nrow = length(final_genes), ncol = nrow(imm_clin),
  dimnames = list(final_genes, imm_clin$sampleID)
)
cm <- match(imm_clin$dnaID, colnames(mat_goi_imm))
for (i in seq_len(nrow(imm_clin))) {
  if (!is.na(cm[i])) final_imm[imm_genes, i] <- mat_goi_imm[, cm[i]]
  final_imm["TFE3_TFEB_fusion", i] <- mitf_imm[i]
}
final_imm <- final_imm[, colnames(final_imm) %in% colnames(imm151_se)]


# 2) TCGA-KIRC ####
tcga_mat <- read_rds(here("output/1.01_dataprep_bulk_TCGA/TCGA_mut_mat.rds"))
colnames(tcga_mat) <- sub("^(([^-]*-){2}[^-]*).*", "\\1", colnames(tcga_mat))

cd       <- as.data.frame(colData(se))
barcodes <- colnames(se)
idx      <- which(cd$cohort == "TCGA" & cd$type == "Tumor")
meta_tcga <- data.frame(
  ptID     = sub("^(([^-]*-){2}[^-]*).*", "\\1", barcodes[idx]),
  sampleID = barcodes[idx],
  stringsAsFactors = FALSE
)

final_tcga <- matrix(
  NA_character_,
  nrow = length(final_genes), ncol = nrow(meta_tcga),
  dimnames = list(final_genes, meta_tcga$sampleID)
)

## GOI → Alt / Wt
tested_tcga  <- intersect(meta_tcga$ptID, colnames(tcga_mat))
mat_goi_tcga <- tcga_mat[common_genes, tested_tcga, drop = FALSE]
for (j in seq_len(nrow(meta_tcga))) {
  pt <- meta_tcga$ptID[j]
  if (pt %in% tested_tcga) {
    calls <- mat_goi_tcga[, pt]
    final_tcga[common_genes, j] <- ifelse(is.na(calls), "Wt", "Alt")
  }
}

## CDKN2A from gene-level copy number (deep deletion ≤ 1 → Alt)
cn_se  <- read_rds(here("data/TCGA/KIRC_tcga_biolinks/KIRC_CNS_gene_lvl_CN_se.rds"))
cn_mat <- assays(cn_se)[["copy_number"]]
rownames(cn_mat) <- rowData(cn_se)$gene_name

barcodes_cn <- colnames(cn_mat)
pt_cn   <- sub("^(([^-]*-){2}[^-]*).*", "\\1", barcodes_cn)
idx_cn  <- match(meta_tcga$ptID, pt_cn)

for (j in seq_len(nrow(meta_tcga))) {
  if (!is.na(idx_cn[j])) {
    val <- cn_mat["CDKN2A", barcodes_cn[idx_cn[j]]]
    final_tcga["CDKN2A", j] <- ifelse(
      is.na(val), NA_character_,
      ifelse(val <= 1, "Alt", "Wt")
    )
  }
}

## TFE3/TFEB fusion — tRCC patients
tRCC_ids <- read_excel(here("data/TCGA/metadata_tRCC_study.xlsx")) %>%
  filter(Histology == "tRCC") %>%
  pull(`Patient ID`)

for (j in seq_len(nrow(meta_tcga))) {
  final_tcga["TFE3_TFEB_fusion", j] <- ifelse(meta_tcga$ptID[j] %in% tRCC_ids, "Alt", "Wt")
}


# 3) JAVELIN Renal 101 ####
jr_se      <- se[, se$cohort == "JR101"]
jr_samples <- colnames(jr_se)

jr_df  <- read_csv(here("data/JR101/JR_mutation_data.csv"))
mat_jr <- as.matrix(jr_df[, -1])
rownames(mat_jr) <- jr_df$HUGO

final_jr <- matrix(
  NA_character_,
  nrow = length(final_genes), ncol = length(jr_samples),
  dimnames = list(final_genes, jr_samples)
)

cm_jr <- match(jr_samples, colnames(mat_jr))
for (k in seq_along(jr_samples)) {
  if (!is.na(cm_jr[k])) {
    calls <- mat_jr[common_genes, cm_jr[k]]
    final_jr[common_genes, k] <- ifelse(
      is.na(calls), NA_character_,
      ifelse(calls == 1, "Alt", "Wt")
    )
  }
}


# Combine ####
all_mut_mat <- cbind(final_imm, final_tcga, final_jr)
saveRDS(all_mut_mat, here(output.path, "all_cohorts_goi_mut_mat.rds"))

sessionInfo()

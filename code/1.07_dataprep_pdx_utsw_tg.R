#' ---
#' title: UTSW PDX (Tumorgraft) RNA-seq SE + mutation matrix
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build a SummarizedExperiment from the UTSW Tumorgraft (PDX) cohort.
#' Raw inputs (frozen at download):
#'   - utsw_tg_rnaseq_data/sup_table9.csv          — TPM matrix (genes × PDX samples)
#'   - utsw_tg_rnaseq_data/pdx_metadata.041721.csv — per-PDX metadata
#'   - sup 5.xlsx — patient-level demographics / clinical
#'   - sup 7.xlsx — pathology data
#'   - sup 8.xlsx — MAF mutation calls
#' Source: supplementary materials of Elias et al., "A renal cell
#' carcinoma tumorgraft platform to advance precision medicine,"
#' Cell Rep 37:110055 (2021). PMID 34818533.
#'   https://pubmed.ncbi.nlm.nih.gov/34818533/
#'   doi: 10.1016/j.celrep.2021.110055
#' Outputs:
#'   - tg_se.rds        SE with log2(TPM+1) assay + sample metadata
#'   - tg_maf.csv       full MAF dataframe
#'   - tg_mut_matrix.rds gene × sample mut/wt matrix (genes mutated in > 5 samples)

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(readxl)

here::i_am("code/1.07_dataprep_pdx_utsw_tg.R")
output.path <- here("output/1.07_dataprep_pdx_utsw_tg")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
tpm <- read_csv(here("data/utsw_tg/utsw_tg_rnaseq_data/sup_table9.csv"),
                show_col_types = FALSE)

mat <- as.matrix(tpm[ , -c(1, 2)])
rownames(mat) <- tpm$symbol


pdx_meta  <- read_csv(here("data/utsw_tg/utsw_tg_rnaseq_data/pdx_metadata.041721.csv"),
                      show_col_types = FALSE)
pt_level  <- read_excel(here("data/utsw_tg/sup 5.xlsx"), skip = 2)
path_data <- read_excel(here("data/utsw_tg/sup 7.xlsx"), skip = 1)


pt.met <- pt_level %>%
  dplyr::select(PatientID, XPID, Race, Age, Ethnicity, Sex,
                `Primary tumor size (cm)`, pT, pN, M, TFE3, TFEB, FH) %>%
  dplyr::rename(ptID = PatientID, tumor_size = `Primary tumor size (cm)`)

path_data <- path_data %>% dplyr::rename(sampleID = SampleID, ptID = PatientID)

meta <- left_join(path_data, pt.met, by = "ptID")


# Subset to samples with RNA-seq ####
meta    <- meta %>% filter(sampleID %in% colnames(mat))
mat     <- mat[, meta$sampleID]
log2tpm <- log2(mat + 1)

se <- SummarizedExperiment(colData = meta,
                           assays  = list(log2tpm = log2tpm))
write_rds(se, here(output.path, "tg_se.rds"))


# Mutation matrix ####
maf <- read_excel(here("data/utsw_tg/sup 8.xlsx"))
write_csv(maf, here(output.path, "tg_maf.csv"))

mut_long <- maf %>%
  dplyr::select(Hugo_Symbol, SampleID) %>%
  distinct() %>%
  mutate(status = "mut")

mut_wide <- mut_long %>%
  pivot_wider(names_from  = SampleID,
              values_from = status,
              values_fill = list(status = "wt"))

mut_mat <- as.matrix(mut_wide[, -1])
rownames(mut_mat) <- mut_wide$Hugo_Symbol

mut_mat <- mut_mat[rowSums(mut_mat == "mut") > 5, ]

write_rds(mut_mat, here(output.path, "tg_mut_matrix.rds"))

sessionInfo()

#' ---
#' title: Data Prep — JAVELIN Renal 101
#' author: Roy Elias
#' date: 2023-12-18
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# JAVELIN Renal 101 (NCT02684006): randomized phase III trial of avelumab +
# axitinib vs sunitinib in untreated advanced ccRCC.
# - javelin_renal_log2tpm.csv — log2(TPM+1) expression matrix
#   (HUGO symbols × samples).
# - jav_ren_clin_data.csv — per-sample clinical / demographic / response
#   annotations.
# - JR_mutation_data.csv — gene-level mutation calls (HUGO × samples,
#   1 = altered, 0 = not altered).
# Source: supplementary materials of Motzer et al., "Avelumab plus
# axitinib versus sunitinib in advanced renal cell carcinoma:
# biomarker analysis of the phase 3 JAVELIN Renal 101 trial,"
# Nat Med 26:1733-1741 (2020). PMID 32895571.
#   https://pubmed.ncbi.nlm.nih.gov/32895571/
# The expression / clinical / mutation tables above were extracted
# from the supplementary files released with that publication.
# Provenance only: analyses use the frozen unified SE (1.04); this SE is
# rebuilt for the live-vs-frozen check in 1.04.
##########################

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)

here::i_am("code/1.03_dataprep_bulk_JR101.R")
output.path <- here("output/1.03_dataprep_bulk_JR101")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load Data ####
log2tpm <- read_csv(here("data/JR101/javelin_renal_log2tpm.csv"))

mat <- as.matrix(log2tpm[-1])
rownames(mat) <- log2tpm$HUGO
mat <- (2^mat) - 1

## Remove low count genes
keep <- filterByExpr(mat, min.count = 2, min.total.count = 10, min.prop = 0.01)
sum(keep)
mat <- mat[keep, ]
median(colSums(mat))
dim(mat)


# Convert IDs (SYMBOL → ENSEMBL) ####
## 1:Many mappings: prefer the ENSEMBL ID found in the TCGA dataset.
gene_ids <- tibble(SYMBOL = rownames(mat))
df <- clusterProfiler::bitr(
  gene_ids$SYMBOL,
  fromType = "SYMBOL",
  toType   = c("ENSEMBL", "GENETYPE", "SYMBOL"),
  OrgDb    = org.Hs.eg.db
)
gene_ids <- left_join(gene_ids, df)

tcga_genes <- rowData(readRDS(here("output/1.01_dataprep_bulk_TCGA/TCGA_log2tpm_se.rds")))

gene_ids_count <- gene_ids %>% group_by(SYMBOL) %>% mutate(Count = n())
gene_ids_count <- gene_ids_count %>%
  mutate(Use = ifelse(Count == 1, TRUE,
                      ENSEMBL %in% tcga_genes$ENSEMBL & SYMBOL %in% tcga_genes$SYMBOL))
gene_ids_final <- gene_ids_count %>% filter(Use == TRUE, !is.na(ENSEMBL))

mat <- mat[rownames(mat) %in% gene_ids_final$SYMBOL, ]
mat <- mat[gene_ids_final$SYMBOL, ]
sum(rownames(mat) == gene_ids_final$SYMBOL)

rowdata_new <- gene_ids_final %>% dplyr::select(ENSEMBL, SYMBOL, GENETYPE)
rownames(mat) <- rowdata_new$ENSEMBL


# Metadata + final SE ####
df <- read_csv(here("data/JR101/jav_ren_clin_data.csv"))
meta <- data_frame(sampleID = df$ID, type = "Tumor", cohort = "JR101")
meta <- meta %>% filter(sampleID %in% colnames(mat))
mat <- mat[, meta$sampleID]
all(colnames(mat) == meta$sampleID)

mat <- log2(mat + 1)

se <- SummarizedExperiment(
  assays  = list("log2tpm" = mat),
  rowData = rowdata_new,
  colData = meta
)
write_rds(se, here(output.path, "JR101_log2tpm_se.rds"))

sessionInfo()

#' ---
#' title: Data Prep — IMmotion151
#' author: Roy Elias
#' date: 2023-12-18
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# IMmotion151 (NCT02420821): randomized phase III trial of atezolizumab +
# bevacizumab vs sunitinib in untreated metastatic ccRCC.
# - IMmotion151.expression.data.TPM.anon.20201106.tsv — anonymized RNA-seq
#   TPM matrix (Ensembl IDs × samples).
# - IMmotion151_clinical_anon_20201106.csv — anonymized per-sample
#   clinical / demographic / response annotations (header skip = 3 lines).
# - IMmotion151_fmi_anon_20200928.csv — Foundation Medicine targeted DNAseq
#   gene-level mutation calls (genes × FMI sample IDs).
# Source paper: Motzer et al., "Molecular Subsets in Renal Cancer
# Determine Outcome to Checkpoint and Angiogenesis Blockade,"
# Cancer Cell 38:803-817.e4 (2020). PMID 33157048.
#   https://pubmed.ncbi.nlm.nih.gov/33157048/
#   doi: 10.1016/j.ccell.2020.10.011
# Data: European Genome-phenome Archive (EGA) dataset EGAD00001006617
#   https://ega-archive.org/datasets/EGAD00001006617
# Access requires an approved EGA Data Access Agreement with Genentech
# (the original sponsor); the files above are the de-identified
# clinical / RNA-seq / FMI tables released through that mechanism.
##########################

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)

here::i_am("code/1.02_dataprep_bulk_IM151.R")
output.path <- here("output/1.02_dataprep_bulk_IM151")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load Data ####
log2tpm <- read_tsv(here("data/IM151/IMmotion151.expression.data.TPM.anon.20201106.tsv"))
clin    <- read_csv(here("data/IM151/IMmotion151_clinical_anon_20201106.csv"), skip = 3)

## Convert to matrix (de-log2)
mat <- as.matrix(log2tpm[-c(1, 2, 3)])
rownames(mat) <- log2tpm$X1
mat <- (2^mat) - 1

## Remove low count genes
keep <- filterByExpr(mat, min.count = 2, min.total.count = 10, min.prop = 0.01)
sum(keep)
mat <- mat[keep, ]
median(colSums(mat))
dim(mat)


# Full TPM SE (pre-ID conversion) ####
gene_ids <- log2tpm[, 1:3]
rowDat <- gene_ids %>% filter(X1 %in% rownames(mat))
all(rowDat$X1 == rownames(mat))
colDat <- clin %>%
  dplyr::rename(sampleID = RNASEQ_SAMPLE_ID) %>%
  filter(sampleID %in% colnames(mat)) %>%
  dplyr::select(sampleID, everything())
colDat$sampleID <- factor(colDat$sampleID, levels = colnames(mat))
colDat <- colDat %>% arrange(sampleID)
all(colDat$sampleID == colnames(mat))

se_full <- SummarizedExperiment(
  assays  = list("tpm" = mat),
  rowData = rowDat,
  colData = colDat
)
write_rds(se_full, here(output.path, "IM151_tpm_full_se.rds"))


# Convert IDs (ENTREZID → ENSEMBL) ####
## 1:Many mappings: prefer the ENSEMBL ID found in the TCGA dataset
gene_ids <- dplyr::select(log2tpm, X1:gene_name) %>%
  separate(X1, into = c("drop", "ENTREZID"), remove = FALSE, sep = ":") %>%
  filter(X1 %in% rownames(mat))

df <- clusterProfiler::bitr(
  gene_ids$ENTREZID,
  fromType = "ENTREZID",
  toType   = c("ENSEMBL", "GENETYPE", "SYMBOL", "ENTREZID"),
  OrgDb    = org.Hs.eg.db
)
gene_ids <- left_join(gene_ids, df)

tcga_genes <- rowData(readRDS(here("output/1.01_dataprep_bulk_TCGA/TCGA_log2tpm_se.rds")))

gene_ids_count <- gene_ids %>% group_by(SYMBOL) %>% mutate(Count = n())
gene_ids_count <- gene_ids_count %>%
  mutate(Use = ifelse(Count == 1, TRUE,
                      ENSEMBL %in% tcga_genes$ENSEMBL & SYMBOL %in% tcga_genes$SYMBOL))
gene_ids_final <- gene_ids_count %>% filter(Use == TRUE, !is.na(ENSEMBL))

mat <- mat[rownames(mat) %in% gene_ids_final$X1, ]
mat <- mat[gene_ids_final$X1, ]
all(rownames(mat) == gene_ids_final$X1)

rowdata_new <- gene_ids_final %>% dplyr::select(ENSEMBL, SYMBOL, GENETYPE)
rownames(mat) <- rowdata_new$ENSEMBL


# Final log2tpm SE ####
df <- read_csv(here("data/IM151/IMmotion151_clinical_anon_20201106.csv"), skip = 3)
meta <- data_frame(sampleID = df$RNASEQ_SAMPLE_ID, type = "Tumor", cohort = "IM151")
meta <- meta %>% filter(sampleID %in% colnames(mat))
mat <- mat[, meta$sampleID]
all(colnames(mat) == meta$sampleID)

mat <- log2(mat + 1)

se <- SummarizedExperiment(
  assays  = list("log2tpm" = mat),
  rowData = rowdata_new,
  colData = meta
)
write_rds(se, here(output.path, "IM151_log2tpm_se.rds"))


# Full Metadata ####
meta <- left_join(meta, clin, by = c("sampleID" = "RNASEQ_SAMPLE_ID"))
write_tsv(meta, here(output.path, "IM151_meta_full.tsv"))

sessionInfo()

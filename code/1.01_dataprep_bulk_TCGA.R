#' ---
#' title: Data Prep — TCGA KIRC
#' author: Roy Elias
#' date: 2023-12-18
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# Files in data/TCGA/KIRC_tcga_biolinks/ are cached GDCprepare() outputs
# (SummarizedExperiment / data.frame / list objects) — *not* the raw
# per-case GDC downloads, which are the upstream STAR-Counts / MAF /
# segment / BCR Biotab files combined into a single object by
# TCGAbiolinks::GDCprepare. Details regarding download date and file are below:
#
#   kirc_rnaseq_se.rds                      2024-04-16
#     Transcriptome Profiling | Gene Expression Quantification
#     workflow.type = "STAR - Counts"  (assays: unstranded, stranded_*,
#     tpm_unstrand, fpkm_unstrand, fpkm_uq_unstrand)
#
#   kirc_maf.rds                            2024-04-29
#     Simple Nucleotide Variation | Aliquot Ensemble Somatic Variant
#     Merging and Masking (combined MAF across all callers)
#
#   KIRC_CNS_gene_lvl_CN_se.rds             2024-04-29
#     Copy Number Variation | Gene Level Copy Number
#     experimental.strategy = "Genotyping Array",  workflow.type = "ASCAT3"
#
#   clinical_bcr_biotabs.rds                2024-05-21
#     Clinical | BCR Biotab  (per-table list assembled from the BCR
#     biotab .txt files via read_tsv since GDCprepare on Biotab is buggy)
##########################


library(SummarizedExperiment)
library(here)
library(tidyverse)
library(edgeR)

here::i_am("code/1.01_dataprep_bulk_TCGA.R")
output.path <- here("output/1.01_dataprep_bulk_TCGA")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)
source(here("code/functions/format_maf_to_matrix.R"))


# Transcript Data ####
tg_se <- readRDS(here("data/TCGA/KIRC_tcga_biolinks/kirc_rnaseq_se.rds"))

## Subset to TPM
tg_tpm <- SummarizedExperiment(
  assays  = list("tpm" = assays(tg_se)[["tpm_unstrand"]]),
  rowData = rowData(tg_se),
  colData = colData(tg_se)
)

## Remove low count genes (filterByExpr — min tpm of 2 in at least 1% of samples)
keep <- filterByExpr(assays(tg_tpm)[["tpm"]], min.count = 2,
                     min.total.count = 10, min.prop = 0.01)
sum(keep)
tg_tpm <- tg_tpm[keep, ]
median(colSums(assays(tg_tpm)[["tpm"]]))
dim(tg_tpm)

## Gene-ID lookup: frozen reference table instead of a live org.Hs.eg.db query, so
## rownames / SYMBOL match the inputs the CoGAPS NMF was run on (symbols change
## between database versions, e.g. ENSG00000112276 BVES -> POPDC1).
gene_ids <- read_csv(here("data/curated/TCGA_gene_map.csv"), show_col_types = FALSE)

tg_tpm <- tg_tpm[rownames(tg_tpm) %in% gene_ids$gene_id, ]
gene_ids <- gene_ids %>% filter(gene_id %in% rownames(tg_tpm))


# New SummarizedExperiment ####
df <- as.data.frame(colData(tg_tpm))
meta <- data_frame(sampleID = df$barcode, type = df$sample_type, cohort = "TCGA")
meta <- meta %>% mutate(type = if_else(type == "Solid Tissue Normal", "Normal", "Tumor"))

rowdata_new <- gene_ids
tpm <- assays(tg_tpm)[["tpm"]]
logtpm <- log2(tpm + 1)
stopifnot(all(rownames(logtpm) == gene_ids$gene_id))
rownames(logtpm) <- gene_ids$ENSEMBL

se <- SummarizedExperiment(
  assays  = list("log2tpm" = logtpm),
  rowData = rowdata_new,
  colData = meta
)
write_rds(se, here(output.path, "TCGA_log2tpm_se.rds"))


# Patient Metadata ####
clinical <- read_rds(here("data/TCGA/KIRC_tcga_biolinks/clinical_bcr_biotabs.rds"))
clinical <- clinical[["clinical_patient_kirc"]]
clinical <- clinical[-c(1, 2), ]

clinical <- clinical %>% mutate(
  race = case_when(
    race == "BLACK OR AFRICAN AMERICAN" ~ "B",
    race == "WHITE" ~ "W",
    .default = "Other"
  ),
  age = as.numeric(age_at_initial_pathologic_diagnosis),
  tumor_grade = if_else(tumor_grade == "[Not Available]", "GX", tumor_grade),
  stage = if_else(ajcc_pathologic_tumor_stage == "[Discrepancy]", "Missing",
                  ajcc_pathologic_tumor_stage),
  sex = case_when(gender == "FEMALE" ~ "Female", .default = "Male")
)

clinical <- clinical %>% dplyr::select(bcr_patient_barcode, age, tumor_grade, stage, sex)
meta$ptID <- str_extract(meta$sampleID, "^[^-]+-[^-]+-[^-]+")
meta <- left_join(meta, clinical, by = c("ptID" = "bcr_patient_barcode"))

write_tsv(meta, here(output.path, "TCGA.meta.tsv"))


# Somatic Mutation Data ####
kirc_maf <- read_rds(here("data/TCGA/KIRC_tcga_biolinks/kirc_maf.rds"))
kirc_maf <- kirc_maf %>%
  mutate(
    ptID      = sub("^(([^-]*-){2}[^-]*).*", "\\1", Tumor_Sample_Barcode),
    sampleID  = sub("^(([^-]*-){3}[^-]*).*", "\\1", Tumor_Sample_Barcode),
    analyteID = str_sub(Tumor_Sample_Barcode, 20, 20)
  )

kirc_maf <- kirc_maf %>% filter(analyteID != "W")

## Drop duplicate samples per patient
samplelist <- unique(kirc_maf %>% dplyr::select(ptID, Tumor_Sample_Barcode))
samplelist <- samplelist %>% group_by(ptID) %>% slice_head()
kirc_maf <- kirc_maf %>% filter(Tumor_Sample_Barcode %in% samplelist$Tumor_Sample_Barcode)

op <- format_maf_to_matrix(kirc_maf)
dim(op)
write_rds(op, here(output.path, "TCGA_mut_mat.rds"))


sessionInfo()

#' ---
#' title: Data Prep — TRACERx Renal (multi-region bulk RNA-seq)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# TRACERx Renal multi-region RNA-seq + per-sample mutation / sample
# annotation tables for the joint genomic-transcriptomic analysis.
# - tx100_rna_2024/samplecounts.RDS                — gene × sample raw
#                                                    count matrix.
# - tx100_rna_2024/sample_mutation_annotation.csv  — per-sample mutation
#                                                    + clinical annotation.
# - hg38_genelengths/hg38_gene_length.txt          — UCSC hg38 gene
#                                                    lengths (used to
#                                                    convert counts to
#                                                    TPM via DGEobj.utils).
# Source paper: Fernández-Sanromán et al., "Tracking Nongenetic
# Evolution from Primary to Metastatic ccRCC: TRACERx Renal,"
# Cancer Discov 15:OF1-OF23 (2025). PMID 39784160.
#   https://pubmed.ncbi.nlm.nih.gov/39784160/
#   doi: 10.1158/2159-8290.CD-24-0499
##########################

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(DGEobj.utils)

here::i_am("code/1.12_dataprep_bulk_TRACERx.R")
output.path <- here("output/1.12_dataprep_bulk_TRACERx")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Counts + meta — verbatim port of the original 00.9_dataprep_TracerX.R ####
meta   <- read_csv(here("data/TracerXRenal/tx100_rna_2024/sample_mutation_annotation.csv"),
                   show_col_types = FALSE)
counts <- read_rds(here("data/TracerXRenal/tx100_rna_2024/samplecounts.RDS"))
counts <- counts[, colnames(counts) != "K207-R4"]
colnames(counts) <- str_replace(colnames(counts), "-", "_")


# TPM via gene-length normalization (DGEobj.utils, matching original) ####
transcript.lengths <- read_tsv(here("data/hg38_genelengths/hg38_gene_length.txt"),
                               show_col_types = FALSE)

# Remove genes with no length annotation (mostly uncharacterized / pseudogenes)
missing_genes <- rownames(counts)[!rownames(counts) %in% transcript.lengths$Gene_symbol]
counts <- counts[!rownames(counts) %in% missing_genes, ]
glv <- transcript.lengths$Gene_length
names(glv) <- transcript.lengths$Gene_symbol
glv <- glv[rownames(counts)]

tpm     <- convertCounts(counts, unit = "tpm", geneLength = glv)
log2tpm <- log2(tpm + 1)


# Reconcile sample sets ####
# The annotation file lists tumor regions only. Normal-tissue samples
# (named G_/R_/T_K### _N1t1) appear only in the counts matrix. We
# synthesize annotation rows for them with `type = "NORMAL"` and keep
# them in the SE.
#
# NB: the original 00.9_dataprep_TracerX.R was `filter(file !=
# "R_K207_R4_r1")` — for the synthesized normal rows `file` is NA, so
# the predicate evaluates to NA and dplyr::filter silently dropped
# them. We add `| is.na(file)` to explicitly preserve the normals;
# this means the new SE has 242 samples (230 tumor + 12 normal) vs the
# manuscript's 230 (tumor only).
normal.samples <- colnames(log2tpm)[!colnames(log2tpm) %in% meta$sample]
normal.meta <- data.frame(sampleID = normal.samples, type = "NORMAL")
normal.meta$ptID <- sub(".*_(K\\d{3}).*", "\\1", normal.meta$sampleID)

meta <- meta %>% dplyr::rename(ptID = Patient, sampleID = sample)
meta <- bind_rows(meta, normal.meta)
meta <- meta %>% filter(file != "R_K207_R4_r1" | is.na(file))

counts  <- counts[, meta$sampleID]
log2tpm <- log2tpm[, meta$sampleID]


# Save ####
se <- SummarizedExperiment(assays  = list(counts = counts, log2tpm = log2tpm),
                           colData = meta)
write_rds(se, here(output.path, "tracerx_se.rds"))

sessionInfo()

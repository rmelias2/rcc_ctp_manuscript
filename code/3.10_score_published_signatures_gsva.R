#' ---
#' title: GSVA scores of published RCC signatures and correlation with CTP scores
#' author: Roy Elias
#' date: 2026-10-12
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Score published RCC gene signatures (`data/curated/published_signatures.csv`)
#' by GSVA within each bulk dataset (TCGA, IM151, JR101; tumor samples) on the
#' frozen full unified SE from 1.04 (13,344 genes shared by the three
#' datasets), then compute the Pearson correlation of each GSVA score with
#' each CTP score from 3.01.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(GSVA)

here::i_am("code/3.10_score_published_signatures_gsva.R")
output.path <- here("output/3.10_score_published_signatures_gsva")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
sig_tbl  <- read_csv(here("data/curated/published_signatures.csv"), show_col_types = FALSE)
sig_list <- split(sig_tbl$gene, sig_tbl$signature)

zscores <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))

se_full  <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified.rds"))
datasets <- c(TCGA = "TCGA", IM151 = "IM151", JR101 = "JR101")


# GSVA per dataset ####
gsva_scores <- imap(datasets, function(co, dataset) {
  se  <- se_full[!duplicated(rowData(se_full)$SYMBOL), se_full$cohort == co & se_full$type == "Tumor"]
  mat <- assays(se)[["log2tpm"]]
  rownames(mat) <- rowData(se)$SYMBOL
  cat(dataset, ":", nrow(mat), "genes x", ncol(mat), "tumor samples\n")
  gsva(gsvaParam(mat, sig_list, kcdf = "Gaussian", minSize = 2), verbose = FALSE)
})


# Signature genes used per dataset ####
coverage <- imap_dfr(datasets, function(co, dataset) {
  genes <- rowData(se_full)$SYMBOL
  sig_tbl %>%
    group_by(signature) %>%
    summarise(n_genes = n(), n_used = sum(gene %in% genes),
              missing = paste(gene[!gene %in% genes], collapse = ";")) %>%
    mutate(dataset = dataset, .before = 1)
})


# Pearson correlation with CTP scores ####
cor_tbl <- imap_dfr(gsva_scores, function(g, dataset) {
  stopifnot(all(colnames(g) %in% colnames(zscores)))
  cor(t(zscores[, colnames(g)]), t(g), method = "pearson") %>%
    as.data.frame() %>%
    rownames_to_column("CTP") %>%
    pivot_longer(-CTP, names_to = "signature", values_to = "r") %>%
    mutate(dataset = dataset, n = ncol(g), .before = 1)
})
distinct(cor_tbl, dataset, n)


# Save ####
write_csv(cor_tbl,   here(output.path, "CTP_signature_pearson.csv"))
write_csv(coverage,  here(output.path, "signature_gene_coverage.csv"))

sessionInfo()

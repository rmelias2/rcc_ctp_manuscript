#' ---
#' title: Data Prep — IMmotion150
#' author: Roy Elias
#' date: 2026-10-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Phase 2 first-line metastatic RCC: atezolizumab vs atezolizumab + bevacizumab vs sunitinib.
#' McDermott et al. 2018, Nat Med 24:749-757 (PMID 29867230); processed data re-released with
#' Banchereau et al. 2021, Nat Commun 12:3969 (EGA EGAD00001007585, EGAD00001006630).
#' Input: data/IM150/IMmotion150_se.rds,
#' log2(TPM + 1), 30,727 Entrez genes x 247 patients, one sample per patient.
#' Output: SE with gene-symbol rownames (unannotated and duplicated symbols dropped) and the
#' clinical fields used downstream.

library(SummarizedExperiment)
library(here)
library(tidyverse)

here::i_am("code/1.15_dataprep_bulk_IM150.R")
output.path <- here("output/1.15_dataprep_bulk_IM150")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
se <- readRDS(here("data/IM150/IMmotion150_se.rds"))
cat("Raw:", nrow(se), "genes x", ncol(se), "samples\n")


# Gene symbols ####
sym  <- rowData(se)$symbol
keep <- !is.na(sym) & sym != "" & !sym %in% sym[duplicated(sym)]
se   <- se[keep, ]
rownames(se) <- rowData(se)$symbol
cat("Dropped", sum(!keep), "rows without a unique symbol;", nrow(se), "genes kept\n")


# Clinical ####
colData(se) <- colData(se) %>% as.data.frame() %>%
  transmute(sampleID   = colnames(se),
            cohort     = "IM150",
            type       = "Tumor",
            ARM        = recode(ARM, sunitinib = "Sunitinib", atezo = "Atezolizumab",
                                atezo_bev = "Atezolizumab + bevacizumab"),
            PFS_MONTHS = PFS_MONTHS,
            PFS_CENSOR = as.numeric(PFS_EVENT),
            ORR        = as.character(ORR)) %>%
  DataFrame(row.names = colnames(se))
stopifnot(!anyDuplicated(se$sampleID), !anyNA(se$PFS_MONTHS), !anyNA(se$PFS_CENSOR))
print(table(se$ARM))
cat("PFS events:", sum(se$PFS_CENSOR), "of", ncol(se), "\n")

saveRDS(se, here(output.path, "im150_se.rds"))

sessionInfo()

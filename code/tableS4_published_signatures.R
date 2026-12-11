#' ---
#' title: Table S4 — Published RCC gene signatures compared with CTPs
#' author: Roy Elias
#' date: 2026-10-12
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' One row per published signature: source study, where the gene list was
#' taken from, the genes, and the number of genes present in each bulk
#' dataset (used for GSVA in 3.10).

library(here)
library(tidyverse)

here::i_am("code/tableS4_published_signatures.R")
output.path <- here("output/tableS4_published_signatures")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
sig_tbl  <- read_csv(here("data/curated/published_signatures.csv"), show_col_types = FALSE)
coverage <- read_csv(here("output/3.10_score_published_signatures_gsva/signature_gene_coverage.csv"),
                     show_col_types = FALSE)


# One row per signature ####
used <- coverage %>%
  dplyr::select(signature, dataset, n_used) %>%
  pivot_wider(names_from = dataset, values_from = n_used, names_prefix = "N genes used, ")

# JAVELIN Renal 101 signatures are not shown in Figure 2F (see fig2A_ORA.R)
tbl <- sig_tbl %>%
  filter(family != "JAVELIN Renal 101") %>%
  group_by(signature, Family = family, Signature = label, Reference = citation,
           PMID = pmid, DOI = doi, `Gene list source` = source) %>%
  summarise(`N genes` = n(), Genes = paste(gene_published, collapse = ", "), .groups = "drop") %>%
  left_join(used, by = "signature") %>%
  arrange(match(signature, unique(sig_tbl$signature))) %>%
  dplyr::select(-signature)

write_csv(tbl, here(output.path, "tableS4_published_signatures.csv"))

sessionInfo()

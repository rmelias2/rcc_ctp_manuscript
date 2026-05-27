#' ---
#' title: Table S2 — CTP marker-gene aggregate weights
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Wide marker-gene weight table: one row per gene, one column per CTP, cell
#' values are the aggregate marker weight (blank where a gene is not among a
#' CTP's top markers). 

library(here)
library(tidyverse)

here::i_am("code/tableS2_ctp_marker_weights.R")
output.path <- here("output/tableS2_ctp_marker_weights")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
top_genes <- readRDS(here("output/2.03_define_ctps_marker_genes/ctp_topGenes.rds"))

ctp_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Unch", "MP-Ychr",
               "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
               "B-Epi", "B-RenEpi")


# Wide table: rows = gene, columns = CTP, values = weight ####
wide_tbl <- imap(top_genes, function(df, ctp) {
  tibble(gene = rownames(df), CTP = ctp, weight = df$aggWeight)
}) %>%
  bind_rows() %>%
  pivot_wider(names_from = CTP, values_from = weight) %>%
  dplyr::select(gene, all_of(ctp_order)) %>%
  arrange(gene)

write_csv(wide_tbl, here(output.path, "tableS2_ctp_marker_weights.csv"), na = "")

sessionInfo()

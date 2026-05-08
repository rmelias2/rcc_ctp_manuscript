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
#' For each of the 17 CTPs, the top-N marker genes used to define the
#' program along with their aggregate weight. Long format: one row per
#' (CTP, gene). The same `ctp_topGenes` list feeds CTP scoring via
#' rC3TP, so this is the canonical signature definition.

library(here)
library(tidyverse)
library(flextable)

here::i_am("code/tableS2_ctp_marker_weights.R")
output.path <- here("output/tableS2_ctp_marker_weights")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
top_genes <- readRDS(here("output/2.03_define_ctps_marker_genes/ctp_topGenes.rds"))


# Long table: one row per (CTP, rank, gene, weight) ####
ctp_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Unch", "MP-Ychr",
               "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
               "B-Epi", "B-RenEpi")

long_tbl <- imap(top_genes, function(df, ctp) {
  tibble(CTP    = ctp,
         Rank   = seq_len(nrow(df)),
         Gene   = rownames(df),
         Weight = df$aggWeight)
}) %>%
  bind_rows() %>%
  mutate(CTP = factor(CTP, levels = ctp_order)) %>%
  arrange(CTP, Rank)

write_csv(long_tbl, here(output.path, "tableS2_ctp_marker_weights_long.csv"))


# Wide rank-major view: rows = rank, columns = CTP gene + weight ####
wide_gene <- long_tbl %>%
  dplyr::select(CTP, Rank, Gene) %>%
  pivot_wider(names_from = CTP, values_from = Gene)

wide_weight <- long_tbl %>%
  dplyr::select(CTP, Rank, Weight) %>%
  pivot_wider(names_from = CTP, values_from = Weight)

write_csv(wide_gene,   here(output.path, "tableS2_genes_wide.csv"))
write_csv(wide_weight, here(output.path, "tableS2_weights_wide.csv"))


# Docx via flextable (per-CTP block) ####
ft <- flextable(long_tbl) %>%
  set_caption("Table S2. CTP marker genes and aggregate weights") %>%
  colformat_double(j = "Weight", digits = 4) %>%
  bold(part = "header") %>%
  autofit()

flextable::save_as_docx(ft, path = here(output.path, "tableS2_ctp_marker_weights.docx"))

sessionInfo()

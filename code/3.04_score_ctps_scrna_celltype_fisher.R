#' ---
#' title: scRNA-seq cell-type × CTP Fisher enrichment
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' For each scRNA-seq dataset, call cells "significant" for a CTP if
#' their FDR-adjusted one-sided z-score p < 0.05, then run Fisher's
#' exact tests of cell-type × CTP utilization. Output a per-dataset CSV
#' with raw OR, Haldane-Anscombe-smoothed log(OR), winsorized log(OR)
#' for plotting, and BH-adjusted p across all (CTP, cell_type) pairs.

library(here)
library(tidyverse)

set.seed(1)

here::i_am("code/3.04_score_ctps_scrna_celltype_fisher.R")
output.path <- here("output/3.04_score_ctps_scrna_celltype_fisher")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


cutoff_p <- 0.05    # cell-level "on" threshold (BH-adjusted)
winsor_q <- 0.99    # winsor quantile for |log OR|
cc       <- 0.5     # Haldane-Anscombe correction


# Per-dataset wrapper ####
score_fisher <- function(meta, ctps) {
  meta <- meta %>%
    mutate(consolidated_celltype = if_else(is.na(consolidated_celltype),
                                           "Unk", consolidated_celltype))
  zsc <- as.matrix(meta[, ctps, drop = FALSE])

  # one-sided p, then BH per CTP across cells
  pval <- t(1 - pnorm(zsc))
  adj  <- apply(pval, 1, p.adjust, method = "BH")
  adj  <- as.data.frame(adj)
  adj$consolidated_celltype <- meta$consolidated_celltype

  cell_types <- sort(unique(adj$consolidated_celltype))
  rows <- list()
  ii <- 0L

  for (ctp in ctps) {
    on  <- adj[[ctp]] < cutoff_p
    for (ct in cell_types) {
      is_ct <- adj$consolidated_celltype == ct
      a <- sum( is_ct &  on)
      b <- sum(!is_ct &  on)
      d <- sum(!is_ct & !on)
      ce <- sum( is_ct & !on)

      degenerate <- (a + b == 0L) | (ce + d == 0L)
      tbl  <- matrix(c(a, b, ce, d), nrow = 2, byrow = TRUE)
      fobj <- suppressWarnings(fisher.test(tbl))

      raw_or <- if (b == 0 && ce == 0) NA_real_
                else if (b == 0) Inf
                else if (ce == 0) Inf
                else if (a == 0 || d == 0) 0
                else (a * d) / (b * ce)

      logor_smooth <- if (degenerate) 0
                      else log(((a + cc) * (d + cc)) / ((b + cc) * (ce + cc)))

      ii <- ii + 1L
      rows[[ii]] <- data.frame(
        CTP = ctp, cell_type = ct,
        a = a, b = b, c = ce, d = d,
        raw_or = raw_or,
        logor_smooth = logor_smooth,
        viz_logor    = if (degenerate) 0 else logor_smooth,
        p_value      = fobj$p.value,
        degenerate   = degenerate,
        stringsAsFactors = FALSE
      )
    }
  }

  res <- bind_rows(rows) %>%
    mutate(adj.p = p.adjust(p_value, method = "BH"))

  cap_L <- as.numeric(quantile(abs(res$viz_logor), probs = winsor_q, na.rm = TRUE))
  if (!is.finite(cap_L) || cap_L == 0) cap_L <- max(abs(res$viz_logor), na.rm = TRUE)
  if (!is.finite(cap_L) || cap_L == 0) cap_L <- 1

  res %>% mutate(viz_logor_cap = pmax(pmin(viz_logor, cap_L), -cap_L))
}


# Load rC3TP for canonical CTP column names ####
suppressPackageStartupMessages(library(rC3TP))
ctp_cols <- names(ctp_weights)


# Run all three datasets ####
datasets <- list(
  Li       = here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"),
  Zhang    = here("output/3.03_score_ctps_scrna/Zhang/ctp.meta.rds"),
  Alchahin = here("output/3.03_score_ctps_scrna/Alchahin/ctp.meta.rds")
)

for (nm in names(datasets)) {
  message("=== ", nm, " ===")
  meta <- read_rds(datasets[[nm]])
  ctps <- intersect(ctp_cols, colnames(meta))
  res  <- score_fisher(meta, ctps)
  write_csv(res, file.path(output.path,
                           paste0(nm, "_celltype_CTP_fisher.csv")))
}

sessionInfo()

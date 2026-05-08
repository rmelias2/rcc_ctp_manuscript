#' ---
#' title: Figure S9B — Pairwise CTP co-occurrence / mutual-exclusivity heatmap
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Lower-triangle heatmap of pairwise log2(OR) for R1-R4 + MP-Prolif
#' utilization across the full bulk training cohort (TCGA + IM151 +
#' JR101, all samples — tumor + normal). Fisher's exact test per pair,
#' raw p-values (no multiple-testing adjustment given only 10
#' pre-specified pairs). Significance encoded as */**/*** (p < 0.05 /
#' 0.01 / 0.001). Upper triangle and diagonal masked to gray.
#'
#' Adapted from code/11.1_CTP_utilization_co_occur.R in the working repo.

library(here)
library(tidyverse)
library(SummarizedExperiment)
library(ComplexHeatmap)
library(circlize)
library(grid)

here::i_am("code/figS9B_co_occurrence_heatmap.R")
output.path <- here("output/figS9B_co_occurrence_heatmap")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
ctp_util <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
meta     <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
                     show_col_types = FALSE)


# Filter: training cohort (TCGA + IM151 + JR101), all samples (tumor + normal) ####
meta_keep <- meta %>%
  filter(cohort %in% c("TCGA", "IM151", "JR101"))

samples_keep <- intersect(meta_keep$sampleID, colnames(ctp_util))
util_sub     <- ctp_util[, samples_keep, drop = FALSE]

message("samples in util: ", ncol(ctp_util),
        " | TCGA/IM151/JR101 (tumor+normal): ", nrow(meta_keep),
        " | retained: ", ncol(util_sub))


# Pairwise Fisher (5 ccRCC CTPs) ####
ctp_cols <- c("R1", "R2", "R3", "R4", "MP-Prolif")
util_cols <- paste0(ctp_cols, "_util")
stopifnot(all(util_cols %in% rownames(util_sub)))

util_df <- as.data.frame(t(util_sub[util_cols, , drop = FALSE]))

pair_tbl <- combn(util_cols, 2, simplify = FALSE, function(pair) {
  ft <- fisher.test(table(util_df[[pair[1]]], util_df[[pair[2]]]))
  tibble(program1   = pair[1],
         program2   = pair[2],
         odds_ratio = unname(ft$estimate),
         p_value    = ft$p.value)
}) %>%
  bind_rows() %>%
  mutate(odds_ratio = ifelse(is.infinite(odds_ratio), NA, odds_ratio),
         sig        = case_when(p_value < 0.001 ~ "***",
                                p_value < 0.01  ~ "**",
                                p_value < 0.05  ~ "*",
                                TRUE            ~ ""))

write_csv(pair_tbl, here(output.path, "pairwise_fisher_results.csv"))


# Build OR + sig matrices ####
mat_or  <- matrix(NA_real_, length(util_cols), length(util_cols),
                  dimnames = list(util_cols, util_cols))
mat_sig <- matrix("", length(util_cols), length(util_cols),
                  dimnames = list(util_cols, util_cols))

for (i in seq_len(nrow(pair_tbl))) {
  a <- pair_tbl$program1[i]; b <- pair_tbl$program2[i]
  mat_or[a, b]  <- mat_or[b, a]  <- log2(pair_tbl$odds_ratio[i])
  mat_sig[a, b] <- mat_sig[b, a] <- pair_tbl$sig[i]
}
diag(mat_or) <- 0

# Reorder to canonical CTP order
mat_or  <- mat_or[util_cols, util_cols]
mat_sig <- mat_sig[util_cols, util_cols]

# Strip "_util" suffix for display
display <- sub("_util$", "", util_cols)
dimnames(mat_or)  <- list(display, display)
dimnames(mat_sig) <- list(display, display)

# Mask upper triangle + diagonal so only the lower triangle paints colored
mat_or_lower <- mat_or
mat_or_lower[upper.tri(mat_or_lower, diag = TRUE)] <- NA_real_


# Plot ####
or_lim  <- max(abs(mat_or_lower), na.rm = TRUE)
col_fun <- colorRamp2(c(-or_lim, 0, or_lim),
                      c("yellow3", "white", "cyan4"))

h <- Heatmap(
  mat_or_lower,
  name             = "log2(OR)",
  col              = col_fun,
  cluster_rows     = FALSE,
  cluster_columns  = FALSE,
  rect_gp          = gpar(type = "none"),
  row_names_side   = "left",
  column_names_rot = 45,
  row_names_gp     = gpar(fontsize = 10),
  column_names_gp  = gpar(fontsize = 10),
  cell_fun = function(j, i, x, y, w, h, fill) {
    if (i == j) {
      # Self pair: gray box on the diagonal
      grid.rect(x, y, w, h,
                gp = gpar(fill = "gray85", col = "white", lwd = 1))
    } else if (i > j) {
      # Lower triangle: colored cell + significance asterisks
      val <- mat_or[i, j]
      grid.rect(x, y, w, h,
                gp = gpar(fill = col_fun(val), col = "white", lwd = 1))
      s <- mat_sig[i, j]
      if (nzchar(s)) {
        grid.text(s, x, y, gp = gpar(fontsize = 10))
      }
    }
    # Upper triangle (i < j): draw nothing
  },
  heatmap_legend_param = list(
    title  = "log2(OR)",
    at     = c(-or_lim, 0, or_lim),
    labels = c("Exclusivity", "Neutral", "Co-occurrence")
  )
)

pdf(here(output.path, "figS9B_co_occurrence_heatmap.pdf"),
    width = 4, height = 2.6)
ComplexHeatmap::draw(h)
dev.off()

sessionInfo()

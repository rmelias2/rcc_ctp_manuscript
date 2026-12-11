#' ---
#' title: Figure S1A — CD8A vs TIGIT under no/global/gene-wise permutation
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Three scatter panels of CD8A vs TIGIT log2(TPM+1) on the unified
#' top-genes RNA-seq matrix:
#'   1. Original data
#'   2. Gene-wise permutation (per-gene shuffle) 
#'   3. Gene × Sample permutation (global shuffle) 

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ggpubr)
library(ggExtra)
library(cowplot)

set.seed(123)

here::i_am("code/figS1A_genewise_permutation.R")
output.path <- here("output/figS1/figS1A_genewise_permutation")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load unified expression matrix ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL
mat <- assays(se)[[1]]

cd8a  <- as.numeric(mat["CD8A", ])
tigit <- as.numeric(mat["TIGIT", ])


# Permutation variants ####
df_orig <- tibble(CD8A = cd8a, TIGIT = tigit)

mat_full <- mat
mat_full[] <- sample(mat_full)
df_full <- tibble(CD8A  = as.numeric(mat_full["CD8A", ]),
                  TIGIT = as.numeric(mat_full["TIGIT", ]))

df_gwp <- tibble(CD8A = sample(cd8a), TIGIT = sample(tigit))


# Plot helper ####
make_scatter_with_marginals <- function(df, title) {
  p <- ggplot(df, aes(CD8A, TIGIT)) +
    geom_point(size = 0.7, alpha = 0.6, color = "lightblue") +
    stat_cor(r.digits = 2, p.digits = 2, method = "pearson", size = 8 / .pt, output.type = "text") +
    labs(title = title, x = "CD8A (log2 TPM)", y = "TIGIT (log2 TPM)") +
    theme_bw(base_size = 8) +
    theme(plot.title       = element_text(face = "bold", hjust = 0.5, size = 8),
          axis.text        = element_text(size = 8, color = "black"),
          panel.grid.minor = element_blank())
  ggMarginal(p, type = "histogram", margins = "both",
             size = 4, bins = 30, fill = "lightblue", color = "black")
}

p1 <- make_scatter_with_marginals(df_orig, "Original data")
p2 <- make_scatter_with_marginals(df_full, "Gene x Sample permutation")
p3 <- make_scatter_with_marginals(df_gwp,  "Gene-wise permutation")

final_row <- plot_grid(p1, p3, p2, nrow = 1, labels = NULL,
                       align = "hv", rel_widths = c(1, 1, 1))


# Save ####
ggsave(here(output.path, "cd8a_tigit_shuffles_row.pdf"),
       plot = final_row, width = 6.5, height = 2.2, units = "in", device = cairo_pdf, family = "Arial")
ggsave(here(output.path, "cd8a_tigit_shuffles_row.png"),
       plot = final_row, width = 15, height = 5, units = "in",
       dpi = 600, bg = "white")
saveRDS(final_row, here(output.path, "FigS1A_panel.rds"))

sessionInfo()

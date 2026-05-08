#' ---
#' title: Figure S7 — CTP × mutation associations in CheckMate + TRACERx (validation)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Same dotplot logic as Fig 3A but on the validation cohorts:
#' CheckMate 009/010/025 (Braun) and TRACERx Renal multi-region.
#' Reads pre-computed associations from `3.07_associate_ctps_mutations`.

library(here)
library(tidyverse)
library(scales)

here::i_am("code/figS7_validation_dotplot.R")
output.path <- here("output/figS7_validation_dotplot")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
cm_assoc <- read_csv(here("output/3.07_associate_ctps_mutations/checkmate_associations.csv"),
                     show_col_types = FALSE)
tx_assoc <- read_csv(here("output/3.07_associate_ctps_mutations/tracerx_associations.csv"),
                     show_col_types = FALSE)


# Tidy ####
pattern_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                   "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                   "B-Epi", "B-RenEpi",
                   "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
gene_order    <- c("VHL", "PBRM1", "KDM5C", "TSC1", "PTEN", "BAP1",
                   "TP53", "CDKN2A")
dataset_order <- c("CheckMate", "TRACERx")

dot.df <- bind_rows(cm_assoc, tx_assoc) %>%
  mutate(pattern = str_replace(CTP, "_", "-"),
         fdr.bin = case_when(adj.p <= 0.01 ~ "0.01",
                             adj.p <= 0.05 ~ "0.05",
                             adj.p <= 0.10 ~ "0.1",
                             TRUE          ~ "n.s")) %>%
  filter(pattern %in% pattern_order, gene %in% gene_order,
         cohort %in% dataset_order) %>%
  mutate(pattern = factor(pattern, levels = pattern_order),
         gene    = factor(gene, levels = rev(gene_order)),
         cohort  = factor(cohort, levels = dataset_order))


# Plot ####
p <- ggplot(dot.df, aes(x = cohort, y = gene)) +
  geom_point(aes(size = fdr.bin, color = estimate)) +
  scale_size_manual(name = "FDR",
                    values = c("n.s" = 0.5, "0.1" = 1, "0.05" = 1.5, "0.01" = 2),
                    labels = c("≤0.01", "≤0.05", "≤0.1", "n.s"),
                    guide  = guide_legend(keywidth = unit(0.3, "cm"),
                                          keyheight = unit(0.3, "cm"),
                                          title.theme = element_text(size = 8),
                                          label.theme = element_text(size = 6))) +
  scale_color_gradient2(name = "Coef",
                        low = "blue", mid = "white", high = "red",
                        midpoint = 0, limits = c(-0.5, 0.5), oob = squish,
                        guide = guide_colorbar(barwidth = unit(0.3, "cm"),
                                               barheight = unit(2, "cm"),
                                               title.theme = element_text(size = 8),
                                               label.theme = element_text(size = 6))) +
  facet_wrap(~pattern, nrow = 1, scales = "free_x", strip.position = "top") +
  scale_x_discrete(position = "bottom") +
  theme_minimal() +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1,
                                        size = 6, face = "plain"),
        axis.ticks.x     = element_blank(),
        strip.placement  = "outside",
        strip.background = element_blank(),
        panel.border     = element_rect(color = "black", fill = NA),
        strip.text.x     = element_text(angle = -45, hjust = 1.2, vjust = 1,
                                        size = 6, face = "bold"),
        axis.text.y      = element_text(size = 7, face = "plain"),
        panel.spacing.x  = unit(0.1, "cm"),
        panel.grid       = element_blank(),
        axis.title       = element_blank()) +
  labs(y = NULL)

ggsave(here(output.path, "CTP_mutation_dotplot.pdf"),
       plot = p, width = 6, height = 2.5,
       device = cairo_pdf, fallback_resolution = 300)

sessionInfo()

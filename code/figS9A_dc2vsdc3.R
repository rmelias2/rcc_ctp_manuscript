#' ---
#' title: Figure S9A — DC2 vs DC3 facet plot of R1-R4 + MP-Prolif z-scores
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' DC2 vs DC3 scatter from the same destiny DiffusionMap as Fig 4A,
#' faceted by CTP, points colored by CTP z-score. (Fig S9B — Log2OR
#' co-occurrence heatmap of R1-R4 + MP-Prolif — to be written separately.)
#'
#' Direct port of the DC2/DC3 panel in code/10.9_TRAJECTORY.R.

library(here)
library(tidyverse)
library(scales)

here::i_am("code/figS9A_dc2vsdc3.R")
output.path <- here("output/figS9A_dc2vsdc3")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
pseudotime <- read_csv(here("output/3.08_compute_ctp_pseudotime/pseudotime.csv"),
                       show_col_types = FALSE)

ctps    <- c("R1", "R2", "R3", "R4", "MP_Prolif")
dm_long <- pseudotime %>%
  pivot_longer(cols = all_of(ctps), names_to = "CTP", values_to = "score") %>%
  mutate(CTP = factor(CTP, levels = ctps))


# Plot ####
g <- ggplot(dm_long, aes(x = DC2, y = DC3, color = score)) +
  geom_point(size = 0.5) +
  scale_color_viridis_c(limits = c(-4, 4), oob = squish) +
  facet_wrap(~ CTP, nrow = 1) +
  theme_classic(base_size = 11) +
  labs(color = "CTP score") +
  theme(strip.background = element_blank(),
        strip.text       = element_text(color = "black", face = "bold"),
        axis.text        = element_text(color = "black"))

ggsave(here(output.path, "dc2vsdc3_ccRCC_CTPs.pdf"),
       plot = g, width = 7.5, height = 3)

sessionInfo()

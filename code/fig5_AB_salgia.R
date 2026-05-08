#' ---
#' title: Figure 5A/B — Salgia Visium TES distribution + R2/R4 spatial scatter
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: aggregated stacked-bar of CC vs Sarc spot counts colored by
#' TS (Early / Intermediate / Late), with a callout arrow on the
#' "Early in Sarc" subpopulation. Chi-square test global.
#' Panel B: R2 vs R4 z-score scatter across all spots, color-coded by
#' joint utilization (X On / Y On / Both On / Off), Fisher's exact test
#' OR + p-value annotated.
#'
#' Direct port of code/12.1_salgia_visualize_CTPscore.R (panel A) and
#' code/12.2_salgia_CTP_space_relationships.R (panel B); minimal edits
#' (paths only).

library(Seurat)
library(here)
library(tidyverse)
library(scales)
library(broom)

here::i_am("code/fig5_AB_salgia.R")
output.path <- here("output/fig5_AB_salgia")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
seurat_obj <- read_rds(here("output/3.09_score_ctps_salgia/salgia_visium_withCTP.rds"))


# Panel A — Aggregated TES Sarc Early callout ####
agg_stats_data <- seurat_obj@meta.data %>%
  filter(region %in% c("CC", "Sarc"),
         TS %in% c("Early", "Intermediate", "Late"),
         nCount_Spatial > 0) %>%
  mutate(TS = factor(TS, levels = c("Late", "Intermediate", "Early")),
         region = factor(region, levels = c("CC", "Sarc")))

global_chi <- chisq.test(table(agg_stats_data$region, agg_stats_data$TS))
p_val_label <- if (global_chi$p.value < 0.001) {
  "p < 0.001 (***)"
} else {
  paste0("p = ", round(global_chi$p.value, 4))
}

plot_counts <- agg_stats_data %>%
  group_by(region, TS) %>%
  tally() %>%
  group_by(region) %>%
  mutate(cum_n         = rev(cumsum(rev(n))),
         label_y       = cum_n - (n / 2),
         is_early_sarc = (region == "Sarc" & TS == "Early"),
         label_x       = ifelse(is_early_sarc, as.numeric(region) + 0.45, as.numeric(region)),
         arrow_start_x = ifelse(is_early_sarc, as.numeric(region) + 0.42, NA),
         arrow_end_x   = ifelse(is_early_sarc, as.numeric(region) + 0.10, NA)) %>%
  ungroup()

tes_cols <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")

g_A <- ggplot(plot_counts, aes(x = region, y = n, fill = TS)) +
  geom_bar(stat = "identity", position = "stack", width = 0.6) +
  geom_segment(aes(x = arrow_start_x, xend = arrow_end_x,
                   y = label_y, yend = label_y),
               arrow = arrow(length = unit(1.2, "mm"), type = "closed"),
               color = "black", size = 0.4, na.rm = TRUE) +
  geom_text(aes(x = label_x, y = label_y, label = comma(n),
                color = is_early_sarc,
                hjust = ifelse(is_early_sarc, 0, 0.5)),
            size = 2.5, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("TRUE" = "black", "FALSE" = "white")) +
  scale_fill_manual(values = tes_cols) +
  scale_y_continuous(labels = comma, expand = expansion(mult = c(0, 0.15))) +
  scale_x_discrete(expand = expansion(add = c(0.5, 0.8))) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        axis.title.x       = element_blank(),
        legend.position    = "right",
        plot.title         = element_text(face = "bold")) +
  labs(subtitle = paste0("Chi-square: ", p_val_label),
       y = "Total Number of Spots", fill = "TES")

ggsave(here(output.path, "Aggregated_TES_Sarc_Early_Callout.pdf"),
       plot = g_A, width = 3.2, height = 2)


# Panel B — R2 vs R4 scatter + Fisher OR ####
generate_scatter <- function(meta, x_col, y_col, threshold = 2.5) {
  x_util <- paste0(x_col, "_util")
  y_util <- paste0(y_col, "_util")

  df_long <- meta %>%
    dplyr::select(all_of(c(x_col, y_col, x_util, y_util))) %>%
    dplyr::rename(X_val  = all_of(x_col),  Y_val  = all_of(y_col),
                  X_util = all_of(x_util), Y_util = all_of(y_util)) %>%
    mutate(Group = case_when(X_util == 1 & Y_util == 1 ~ "Both On",
                             X_util == 1 & Y_util == 0 ~ "X On",
                             X_util == 0 & Y_util == 1 ~ "Y On",
                             TRUE                       ~ "Off"),
           Group = factor(Group, levels = c("Off", "X On", "Y On", "Both On")))

  fisher_res <- tryCatch(
    fisher.test(table(factor(df_long$X_util, levels = c(0, 1)),
                      factor(df_long$Y_util, levels = c(0, 1)))),
    error = function(e) NULL)

  stats_label <- if (!is.null(fisher_res)) {
    paste0("OR: ", format(fisher_res$estimate, digits = 2, nsmall = 1), "\n",
           "p: ", format.pval(fisher_res$p.value, digits = 2, eps = 0.001))
  } else "Stats Error"

  plot_colors <- c("Off" = "gray85", "X On" = "#377eb8",
                   "Y On" = "#e41a1c", "Both On" = "#984ea3")

  ggplot(df_long, aes(x = X_val, y = Y_val, color = Group)) +
    geom_point(data = df_long %>% arrange(Group), alpha = 0.6, size = 0.5) +
    geom_vline(xintercept = threshold, linetype = "dashed", color = "gray40", linewidth = 0.3) +
    geom_hline(yintercept = threshold, linetype = "dashed", color = "gray40", linewidth = 0.3) +
    labs(x = x_col, y = y_col) +
    scale_color_manual(values = plot_colors) +
    scale_x_continuous(breaks = pretty_breaks(n = 3)) +
    scale_y_continuous(breaks = pretty_breaks(n = 3)) +
    annotate("label",
             x = max(df_long$X_val, na.rm = TRUE) * 0.98,
             y = max(df_long$Y_val, na.rm = TRUE) * 0.98,
             label = stats_label, hjust = 1, vjust = 1, size = 3,
             fill = alpha("white", 0.8), label.size = NA,
             label.padding = unit(0.15, "lines")) +
    theme_minimal(base_size = 8) +
    theme(legend.position = "none",
          axis.title      = element_text(size = 8, face = "bold"),
          axis.text       = element_text(size = 7),
          panel.grid      = element_blank(),
          panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.3),
          plot.margin     = unit(c(0, 0, 0, 0), "cm"))
}

g_B <- generate_scatter(as.data.frame(seurat_obj@meta.data),
                        x_col = "R2", y_col = "R4", threshold = 2.5)

ggsave(here(output.path, "R2vsR4.pdf"),
       plot = g_B, width = 2, height = 2, dpi = 500, bg = "white")

sessionInfo()

#' ---
#' title: Figure 5A/B — Salgia Visium TS distribution + R2/R4 spatial scatter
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


# Panel A — Aggregated TS Sarc Early callout ####
agg_stats_data <- seurat_obj@meta.data %>%
  filter(region %in% c("CC", "Sarc"),
         TS %in% c("Early", "Intermediate", "Late"),
         nCount_Spatial > 0) %>%
  mutate(TS = factor(TS, levels = c("Late", "Intermediate", "Early")),
         region = factor(region, levels = c("CC", "Sarc")))

global_chi <- chisq.test(table(agg_stats_data$region, agg_stats_data$TS))
p_val_label <- if (global_chi$p.value < 2.2e-16) {
  "p < 2.2e-16"
} else {
  paste0("p = ", format.pval(global_chi$p.value, digits = 2, eps = 1e-16))
}

pt_to_mm <- 8 / .pt

plot_counts <- agg_stats_data %>%
  group_by(region, TS) %>%
  tally() %>%
  group_by(region) %>%
  mutate(frac    = n / sum(n),
         total   = sum(n)) %>%
  ungroup()

totals <- plot_counts %>% distinct(region, total)

ts_cols <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")

g_A <- ggplot(plot_counts, aes(x = region, y = frac, fill = TS)) +
  geom_bar(stat = "identity", position = "stack", width = 0.45,
           color = "black", linewidth = 0.2) +
  geom_text(aes(label = ifelse(frac >= 0.05,
                               paste0(round(frac * 100), "%"), "")),
            position = position_stack(vjust = 0.5),
            size = pt_to_mm, color = "white", fontface = "bold") +
  geom_text(data = totals, inherit.aes = FALSE,
            aes(x = region, y = 1, label = comma(total)),
            vjust = -0.4, size = pt_to_mm) +
  scale_fill_manual(values = ts_cols) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.08))) +
  labs(subtitle = p_val_label, x = NULL,
       y = "Fraction of spots", fill = "TS") +
  theme_classic(base_size = 8) +
  theme(axis.text       = element_text(size = 8, color = "black"),
        axis.title      = element_text(size = 8),
        plot.subtitle   = element_text(size = 8, color = "black",
                                       margin = margin(b = 2)),
        legend.title    = element_text(size = 8),
        legend.text     = element_text(size = 8),
        legend.key.size = unit(3, "mm"),
        panel.grid      = element_blank(),
        plot.margin     = margin(2, 2, 2, 2),
        text            = element_text(family = "sans", size = 8))

ggsave(here(output.path, "Aggregated_TS_Sarc_Early_Callout.pdf"),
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

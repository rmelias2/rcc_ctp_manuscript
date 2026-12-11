#' ---
#' title: Figure 5A-C — Salgia Visium TS distribution, R2/R4 spatial scatter, spatial cases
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
#' Panel C: cases 7449 / 4348 / 4352 x (H&E / Region / TS / Trajectory).
#'

library(Seurat)
library(here)
library(tidyverse)
library(scales)
library(broom)
library(patchwork)
library(ComplexHeatmap)

here::i_am("code/fig5_AB_salgia.R")
output.path <- here("output/fig5/fig5_AB_salgia")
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
                     breaks = seq(0, 1, 0.25), limits = c(0, 1.36),
                     expand = expansion(mult = c(0, 0))) +
  annotate("text", x = 1.5, y = 1.3, label = p_val_label, size = pt_to_mm) +
  guides(fill = guide_legend(nrow = 2)) +
  labs(x = NULL, y = "Fraction of spots", fill = NULL) +
  theme_classic(base_size = 8) +
  theme(axis.text       = element_text(size = 8, color = "black"),
        axis.title      = element_text(size = 8),
        plot.subtitle   = element_text(size = 8, color = "black",
                                       margin = margin(b = 2)),
        legend.title    = element_text(size = 8),
        legend.text     = element_text(size = 8),
        legend.key.size = unit(3, "mm"),
        legend.position = "bottom",
        panel.grid      = element_blank(),
        plot.margin     = margin(2, 2, 2, 2),
        text            = element_text(family = "Arial", size = 8))

ggsave(here(output.path, "Aggregated_TS_Sarc_Early_Callout.pdf"),
       plot = g_A, width = 3.2, height = 2, device = cairo_pdf)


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
    paste0("OR = ", format(fisher_res$estimate, digits = 2, nsmall = 1), "\n",
           "p = ", signif(fisher_res$p.value, 2))
  } else "Stats Error"

  plot_colors <- c("Off" = "gray85", "X On" = "#377eb8",
                   "Y On" = "#e41a1c", "Both On" = "#984ea3")

  ggplot(df_long, aes(x = X_val, y = Y_val, color = Group)) +
    geom_point(data = df_long %>% arrange(Group), alpha = 0.6, size = 0.5) +
    geom_vline(xintercept = threshold, linetype = "dashed", color = "gray40", linewidth = 0.3) +
    geom_hline(yintercept = threshold, linetype = "dashed", color = "gray40", linewidth = 0.3) +
    labs(x = paste(x_col, "CTPscore"), y = paste(y_col, "CTPscore"), color = NULL) +
    scale_color_manual(values = plot_colors, labels = c("Off" = "Neither", "X On" = paste(x_col, "only"), "Y On" = paste(y_col, "only"), "Both On" = "Both"),
                       guide = guide_legend(nrow = 2, override.aes = list(size = 2, alpha = 1))) +
    scale_x_continuous(breaks = pretty_breaks(n = 3)) +
    scale_y_continuous(breaks = pretty_breaks(n = 3)) +
    annotate("text",
             x = max(df_long$X_val, na.rm = TRUE) * 0.98,
             y = max(df_long$Y_val, na.rm = TRUE) * 0.98,
             label = stats_label, hjust = 1, vjust = 1, size = 8 / .pt) +
    theme_minimal(base_size = 8) +
    theme(legend.position = "bottom",
          text            = element_text(family = "Arial", size = 8),
          legend.key.size = unit(3, "mm"),
          legend.text     = element_text(size = 8),
          axis.title      = element_text(size = 8),
          axis.text       = element_text(size = 8, color = "black"),
          panel.grid      = element_blank(),
          panel.border    = element_rect(color = "black", fill = NA, linewidth = 0.3),
          plot.margin     = unit(c(0, 0, 0, 0), "cm"))
}

g_B <- generate_scatter(as.data.frame(seurat_obj@meta.data),
                        x_col = "R2", y_col = "R4", threshold = 2.5)

ggsave(here(output.path, "R2vsR4.pdf"),
       plot = g_B, width = 2, height = 2, dpi = 500, bg = "white", device = cairo_pdf)


# Panel C — spatial cases ####
ts_cols   <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")
traj_cols <- c("PBRM1-like" = "brown", "BAP1-like" = "blue")
region_cols <- c(CC = "royalblue3", Sarc = "brown3", Mixed = "orchid", Stroma = "gray70", Necrosis = "black")
bg <- c(Stroma = "gray70", Necrosis = "black", Mixed = "orchid")
cases <- c(case7449 = 1.8, case4348 = 5, case4352 = 4) * 0.55
cell <- function(img, what) {
  g <- switch(what,
    HE         = SpatialDimPlot(seurat_obj, images = img, pt.size.factor = 0, crop = TRUE),
    Region     = SpatialDimPlot(seurat_obj, images = img, group.by = "region", cols = region_cols, crop = TRUE, pt.size.factor = cases[[img]], image.alpha = 0),
    TS         = SpatialDimPlot(seurat_obj, images = img, group.by = "TS", cols = c(ts_cols, bg), crop = TRUE, pt.size.factor = cases[[img]], image.alpha = 0, stroke = NA),
    Trajectory = SpatialDimPlot(seurat_obj, images = img, group.by = "Trajectory", cols = c(traj_cols, bg), crop = TRUE, pt.size.factor = cases[[img]], image.alpha = 0, stroke = NA))
  g + theme_void() + theme(legend.position = "none", plot.margin = margin(1, 1, 1, 1))
}
lab <- function(s, rot = 90) ggplot() + annotate("text", 0, 0, label = s, angle = rot, size = pt_to_mm, family = "Arial") + theme_void()
rows <- c(HE = "H&E", Region = "Region", TS = "TS", Trajectory = "Trajectory")
c.list <- c(list(plot_spacer()), map(names(cases), ~ lab(sub("case", "Case ", .x), 0)))
for (r in names(rows)) c.list <- c(c.list, list(lab(rows[[r]])), map(names(cases), ~ cell(.x, r)))
g_C <- ggrastr::rasterise(wrap_plots(c.list, ncol = length(cases) + 1, widths = c(0.12, rep(1, length(cases))), heights = c(0.12, 1, 1, 1, 1)), dpi = 300)
lp <- list(title_gp = gpar(fontsize = 8, fontfamily = "Arial"), labels_gp = gpar(fontsize = 8, fontfamily = "Arial"))
pk <- function(v, ttl) do.call(Legend, c(list(labels = names(v), title = ttl, legend_gp = gpar(fill = v)), lp))
g_C.leg <- grid.grabExpr(draw(packLegend(pk(region_cols, "Region"), pk(ts_cols, "Transcriptomic stage"), pk(traj_cols, "Trajectory"),
  row_gap = unit(5, "mm")), x = unit(0, "npc"), just = "left"))

saveRDS(list(A = g_A, B = g_B, C = patchworkGrob(g_C), C.leg = g_C.leg), here(output.path, "Fig5ABC_panels.rds"))

sessionInfo()

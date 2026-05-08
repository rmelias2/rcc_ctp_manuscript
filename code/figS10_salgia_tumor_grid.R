#' ---
#' title: Figure S10 — Per-tumor spatial CTP score grid + Histology/Region/TES/Trajectory grid (Salgia Visium)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel S10A — `Tumor_CTP_Grid.pdf`: 8 tumor-section columns ×
#' (H&E + Region + 5 R/MP-Prolif CTPs) rows. CTP rows show per-spot
#' z-score, blue→yellow→red Spectral, range [-1, 5].
#' Companion — `Final_Histology_Region_Traj_Grid.pdf` (used to derive
#' Fig 5C in Illustrator): 4-row grid (H&E / Region / TS / Trajectory)
#' across the 8 cases.
#'
#' Direct port of code/12.1_salgia_visualize_CTPscore.R; minimal edits
#' (paths only). The original used `Trajectory` (defined in legacy
#' 12.0_salgia_CTPscore.R); we use `trajectory2` from the new
#' 3.09_score_ctps_salgia.R, which encodes the same logic.

library(Seurat)
library(here)
library(tidyverse)
library(matrixStats)
library(patchwork)
library(grid)
library(scales)
library(RColorBrewer)

here::i_am("code/figS10_salgia_tumor_grid.R")
output.path <- here("output/figS10_salgia_tumor_grid")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
seurat_obj <- read_rds(here("output/3.09_score_ctps_salgia/salgia_visium_withCTP.rds"))


# Per-image point sizes (smaller cases → bigger spots) ####
imgs <- Images(seurat_obj)
pt_by_img <- setNames(rep(1.8, length(imgs)), imgs)
pt_by_img[c("case4346", "case4348", "case4350")] <- 5
pt_by_img["case4352"] <- 4
get_pt <- function(img) if (!is.na(pt_by_img[img])) pt_by_img[[img]] else 1.8

img_label <- function(img) {
  cells_img <- rownames(GetTissueCoordinates(seurat_obj, image = img))
  pid <- unique(na.omit(seurat_obj$patient_id[cells_img]))
  if (length(pid) == 1) pid else sub("_img$", "", img)
}


# Tumor CTP grid (Panel S10A) ####
make_row <- function(ctp, show_patient_titles = FALSE, legend_host_img = NULL) {
  lab_plot <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = ctp, angle = 90,
             size = 4.2, fontface = "bold") + theme_void()

  row_plots <- lapply(imgs, function(img) {
    title_txt <- if (show_patient_titles) img_label(img) else NULL
    is_legend_host <- !is.null(legend_host_img) && identical(img, legend_host_img)
    SpatialFeaturePlot(seurat_obj, images = img, features = ctp,
                       pt.size.factor = get_pt(img), crop = TRUE) +
      scale_fill_gradientn(
        colours = rev(brewer.pal(n = 11, name = "Spectral")),
        values  = scales::rescale(c(-1, 0, 5)),
        limits  = c(-1, 5), oob = scales::squish) +
      ggtitle(title_txt) +
      theme(plot.title      = element_text(size = 10, hjust = 0.5),
            plot.margin     = margin(2, 2, 2, 2),
            legend.position = if (is_legend_host) "top" else "none",
            legend.title    = element_blank(),
            legend.text     = element_text(size = 7)) +
      guides(fill = guide_colorbar(barheight = unit(3, "mm"),
                                   barwidth  = unit(22, "mm"),
                                   ticks = FALSE))
  })

  strip <- wrap_plots(row_plots, ncol = length(imgs))
  wrap_plots(lab_plot, strip, ncol = 2, widths = c(0.06, 1))
}

ctp_order <- c("R1", "R2", "R4", "R3", "MP-Prolif")
rows <- lapply(seq_along(ctp_order), function(i) {
  make_row(ctp = ctp_order[i],
           show_patient_titles = (i == 1),
           legend_host_img     = if (i == 1) imgs[1] else NULL)
})
grid_rows <- wrap_plots(rows, ncol = 1)


# Histology + Region top strips ####
label_width <- 0.06

just_image_plot <- function(img) {
  SpatialDimPlot(seurat_obj, images = img, pt.size.factor = 0, crop = TRUE) +
    ggtitle(img_label(img)) + theme_void() +
    theme(plot.title = element_text(size = 10, hjust = 0.5),
          plot.margin = margin(2, 2, 2, 2), legend.position = "none")
}

top_strip_core   <- wrap_plots(lapply(imgs, just_image_plot), ncol = length(imgs))
top_left_spacer  <- ggplot() + theme_void()
top_row          <- top_left_spacer + top_strip_core +
  plot_layout(widths = c(label_width, 1))

region_cols <- c("Stroma" = "gray70", "Sarc" = "brown3",
                 "CC" = "royalblue3", "Necrosis" = "black", "Mixed" = "orchid")

region_plot <- function(img) {
  SpatialDimPlot(seurat_obj, images = img, group.by = "region",
                 cols = region_cols, crop = TRUE,
                 pt.size.factor = get_pt(img), image.alpha = 0) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2), legend.position = "none")
}

region_strip_core  <- wrap_plots(lapply(imgs, region_plot), ncol = length(imgs))
region_left_spacer <- ggplot() + theme_void()
region_row         <- region_left_spacer + region_strip_core +
  plot_layout(widths = c(label_width, 1))


# Assemble + save Tumor_CTP_Grid ####
final_plot <- top_row / region_row / grid_rows +
  plot_layout(heights = c(1, 1, length(ctp_order)))

col_w <- 2.6; row_h <- 2.6
W <- col_w * length(imgs)
H <- row_h * (length(ctp_order) + 2)

grDevices::pdf(here(output.path, "Tumor_CTP_Grid.pdf"),
               width = W, height = H, useDingbats = FALSE)
print(final_plot); dev.off()
ggsave(here(output.path, "Tumor_CTP_Grid.png"),
       final_plot, width = W, height = H, units = "in", dpi = 300)


# Final Histology / Region / TS / Trajectory grid (Fig 5C source) ####
actual_imgs <- names(seurat_obj@images)

tes_cols <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red",
              "Other" = "gray70", "Stroma" = "gray90",
              "Necrosis" = "black", "Mixed" = "orchid")
traj_cols <- c("BAP1-like" = "blue", "PBRM1-like" = "brown",
               "Other" = "gray70", "Stroma" = "gray90",
               "Necrosis" = "black", "Mixed" = "orchid")

# Histology strip
top_strip <- wrap_plots(lapply(actual_imgs, function(img) {
  SpatialDimPlot(seurat_obj, images = img, pt.size.factor = 0, crop = TRUE) +
    ggtitle(img) + theme_void() +
    theme(plot.title = element_text(size = 10, hjust = 0.5, face = "bold"),
          plot.margin = margin(2, 2, 2, 2), legend.position = "none")
}), ncol = length(actual_imgs))
top_row <- ggplot() + theme_void() + top_strip +
  plot_layout(widths = c(label_width, 1))

# Region strip
region_strip <- wrap_plots(lapply(actual_imgs, function(img) {
  SpatialDimPlot(seurat_obj, images = img, group.by = "region",
                 cols = region_cols, crop = TRUE,
                 pt.size.factor = get_pt(img), image.alpha = 0) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2), legend.position = "none")
}), ncol = length(actual_imgs))
region_spacer <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "Region",
           angle = 90, size = 4.2, fontface = "bold") + theme_void()
region_row <- region_spacer + region_strip + plot_layout(widths = c(label_width, 1))

# Trajectory strip
traj_strip <- wrap_plots(lapply(actual_imgs, function(img) {
  SpatialDimPlot(seurat_obj, images = img, group.by = "Trajectory",
                 cols = traj_cols, crop = TRUE,
                 pt.size.factor = get_pt(img), image.alpha = 0.5, stroke = NA) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2), legend.position = "none")
}), ncol = length(actual_imgs))
traj_spacer <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "Trajectory",
           angle = 90, size = 4.2, fontface = "bold") + theme_void()
traj_row <- traj_spacer + traj_strip + plot_layout(widths = c(label_width, 1))

# TES strip
tes_strip <- wrap_plots(lapply(actual_imgs, function(img) {
  SpatialDimPlot(seurat_obj, images = img, group.by = "TS",
                 cols = tes_cols, crop = TRUE,
                 pt.size.factor = get_pt(img), image.alpha = 0.5, stroke = NA) +
    theme_void() +
    theme(plot.margin = margin(2, 2, 2, 2), legend.position = "none")
}), ncol = length(actual_imgs))
tes_spacer <- ggplot() +
  annotate("text", x = 0.5, y = 0.5, label = "TES",
           angle = 90, size = 4.2, fontface = "bold") + theme_void()
tes_row <- tes_spacer + tes_strip + plot_layout(widths = c(label_width, 1))

final_summary_plot <- top_row / region_row / tes_row / traj_row +
  plot_layout(heights = c(1, 1, 1, 1))

W <- 2.6 * length(actual_imgs)
H <- 2.6 * 4
ggsave(here(output.path, "Final_Histology_Region_Traj_Grid.png"),
       final_summary_plot, width = W, height = H, dpi = 300)
grDevices::pdf(here(output.path, "Final_Histology_Region_Traj_Grid.pdf"),
               width = W, height = H, useDingbats = FALSE)
print(final_summary_plot); dev.off()


# Panel — Trajectory % per case, sorted by PBRM1-like fraction ####
# Direct port of code/12.1_salgia_visualize_CTPscore.R
library(broom)

traj_summary <- seurat_obj@meta.data %>%
  filter(region %in% c("CC", "Sarc"),
         Trajectory %in% c("BAP1-like", "PBRM1-like", "Other"),
         nCount_Spatial > 0) %>%
  group_by(case_id, Trajectory) %>%
  tally() %>%
  group_by(case_id) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

case_order <- traj_summary %>%
  filter(Trajectory == "PBRM1-like") %>%
  arrange(proportion) %>%
  pull(case_id)

traj_summary <- traj_summary %>%
  mutate(case_id = factor(case_id, levels = case_order))

traj_cols_bar <- c("BAP1-like" = "blue", "PBRM1-like" = "brown", "Other" = "gray90")

traj_case_plot <- ggplot(traj_summary, aes(x = case_id, y = proportion, fill = Trajectory)) +
  geom_bar(stat = "identity", position = "stack", width = 0.75) +
  scale_fill_manual(values = traj_cols_bar) +
  scale_y_continuous(labels = scales::percent, expand = c(0, 0)) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x        = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position    = "bottom",
        axis.title.x       = element_blank()) +
  labs(y = "Percentage of Spots", fill = "Trajectory")

ggsave(here(output.path, "Trajectory_Distribution_by_PBRM1_Fraction.pdf"),
       plot = traj_case_plot, width = 3, height = 2)


# Panel — TS by region (CC vs Sarc) per case, faceted with chi-square ####
stats_data <- seurat_obj@meta.data %>%
  filter(region %in% c("CC", "Sarc"),
         TS %in% c("Early", "Intermediate", "Late"),
         nCount_Spatial > 0) %>%
  mutate(TS     = factor(TS,     levels = c("Late", "Intermediate", "Early")),
         region = factor(region, levels = c("CC", "Sarc")))

chi_symbols <- stats_data %>%
  group_by(case_id) %>%
  group_modify(~ {
    tab <- table(droplevels(.x$region), droplevels(.x$TS))
    if (nrow(tab) > 1 & ncol(tab) > 1) tidy(chisq.test(tab))
    else                                tibble(p.value = NA)
  }) %>%
  filter(!is.na(p.value)) %>%
  mutate(symbol = case_when(p.value < 0.001 ~ "***",
                            p.value < 0.01  ~ "**",
                            p.value < 0.05  ~ "*",
                            TRUE            ~ "ns"))

plot_data <- stats_data %>%
  group_by(case_id, region, TS) %>%
  tally() %>%
  group_by(case_id, region) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

ts_cols_bar <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")

tes_barplot <- ggplot(plot_data, aes(x = region, y = proportion, fill = TS)) +
  geom_bar(stat = "identity", position = "stack", width = 0.7) +
  geom_text(data = chi_symbols,
            aes(x = 1.5, y = 1.05, label = symbol),
            inherit.aes = FALSE, size = 5, fontface = "bold") +
  facet_wrap(~ case_id, ncol = 4) +
  scale_fill_manual(values = ts_cols_bar) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1.1)) +
  theme_minimal(base_size = 10) +
  theme(panel.grid.major.x = element_blank(),
        strip.text         = element_text(face = "bold"),
        axis.title.x       = element_blank(),
        legend.position    = "bottom") +
  labs(y = "Percentage of Spots", fill = "Evolutionary Stage")

ggsave(here(output.path, "TES_distribution_faceted_barplots.pdf"),
       plot = tes_barplot, width = 3, height = 3)


# Panel — Pairwise OR scatter grid (R1, R2, R3, R4, MP-Prolif) ####
# Direct port of code/12.2_salgia_CTP_space_relationships.R
meta <- as.data.frame(seurat_obj@meta.data)
ctps_of_interest <- c("R1", "R2", "R3", "R4", "MP-Prolif")

generate_subplot <- function(data, x_col_name, y_col_name, threshold = 2.5) {
  x_util_col <- paste0(x_col_name, "_util")
  y_util_col <- paste0(y_col_name, "_util")

  df_long <- data %>%
    dplyr::select(all_of(c(x_col_name, y_col_name, x_util_col, y_util_col))) %>%
    dplyr::rename(X_val = all_of(x_col_name),  Y_val  = all_of(y_col_name),
                  X_util = all_of(x_util_col), Y_util = all_of(y_util_col)) %>%
    mutate(Group = case_when(X_util == 1 & Y_util == 1 ~ "Both On",
                             X_util == 1 & Y_util == 0 ~ "X On",
                             X_util == 0 & Y_util == 1 ~ "Y On",
                             TRUE                      ~ "Off"),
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
    labs(x = x_col_name, y = y_col_name) +
    scale_color_manual(values = plot_colors) +
    scale_x_continuous(breaks = scales::pretty_breaks(n = 3)) +
    scale_y_continuous(breaks = scales::pretty_breaks(n = 3)) +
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

n_vars <- length(ctps_of_interest)
matrix_plots <- list()
for (row_idx in 2:n_vars) {
  y_name <- ctps_of_interest[row_idx]
  for (col_idx in 1:(n_vars - 1)) {
    x_name <- ctps_of_interest[col_idx]
    if (col_idx < row_idx) {
      p <- generate_subplot(meta, x_col_name = x_name, y_col_name = y_name, threshold = 2.5)
      if (row_idx < n_vars) {
        p <- p + theme(axis.text.x = element_blank(), axis.title.x = element_blank())
      }
      if (col_idx > 1) {
        p <- p + theme(axis.text.y = element_blank(), axis.title.y = element_blank())
      }
      matrix_plots[[length(matrix_plots) + 1]] <- p
    } else {
      matrix_plots[[length(matrix_plots) + 1]] <- plot_spacer()
    }
  }
}

grid_dim <- n_vars - 1
final_design <- wrap_plots(matrix_plots, ncol = grid_dim, nrow = grid_dim,
                           heights = 1, widths = 1)

ggsave(here(output.path, "CTP_scatter_matrix.pdf"),
       plot = final_design, width = 6, height = 6, dpi = 300, bg = "white")
ggsave(here(output.path, "CTP_scatter_matrix.png"),
       plot = final_design, width = 6, height = 6, dpi = 600, bg = "white")

sessionInfo()

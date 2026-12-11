#' ---
#' title: Figure S11/S12 — Salgia Visium per-case spatial panels
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Figure S11 — A: 8 cases x (H&E / Region / TS / Trajectory); B: trajectory
#' fraction per case; C: TS in CC vs Sarc per case (chi-square); D: pairwise
#' utilization scatter matrix for R1, R2, R4, R3, MP-Prolif (Fisher OR).
#' Figure S12 — 8 cases x (H&E / Region / R1 / R2 / R4 / R3 / MP-Prolif)
#' CTPscores on the paper heatmap scale (blue-black-yellow, -4 to 4).
#' Panels are assembled in figS11.R and figS12.R.
#'


library(Seurat)
library(here)
library(tidyverse)
library(matrixStats)
library(patchwork)
library(grid)
library(scales)
library(RColorBrewer)
library(ComplexHeatmap)
library(broom)

here::i_am("code/figS11S12_salgia_tumor_grid.R")
output.path <- here("output/figS11/figS11S12_salgia_tumor_grid")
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


# Shared styling + grid helpers ####
pt8 <- 8 / .pt
th <- theme_classic(base_size = 8) +
  theme(text = element_text(family = "Arial", size = 8), axis.text = element_text(size = 8, color = "black"),
        axis.title = element_text(size = 8), legend.text = element_text(size = 8), legend.title = element_text(size = 8),
        strip.background = element_blank(), strip.text = element_text(size = 8), legend.key.size = unit(3, "mm"),
        plot.margin = margin(2, 2, 2, 2))
ts_cols     <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")
traj_cols   <- c("PBRM1-like" = "brown", "BAP1-like" = "blue")
region_cols <- c(CC = "royalblue3", Sarc = "brown3", Mixed = "orchid", Stroma = "gray70", Necrosis = "black")
bg <- c(Other = "gray70", Stroma = "gray70", Necrosis = "black", Mixed = "orchid")
case_lab <- function(img) sub("case", "Case ", img)
lab <- function(s, rot = 90) ggplot() + annotate("text", 0, 0, label = s, angle = rot, size = pt8, family = "Arial") + theme_void()
lp <- list(title_gp = gpar(fontsize = 8, fontfamily = "Arial"), labels_gp = gpar(fontsize = 8, fontfamily = "Arial"))
pk <- function(v, ttl) do.call(Legend, c(list(labels = names(v), title = ttl, legend_gp = gpar(fill = v)), lp))
grid_of <- function(rows, cell) {
  l <- c(list(plot_spacer()), map(imgs, ~ lab(case_lab(.x), 0)))
  for (r in names(rows)) l <- c(l, list(lab(rows[[r]])), map(imgs, ~ cell(.x, r)))
  wrap_plots(l, ncol = length(imgs) + 1, widths = c(0.18, rep(1, length(imgs))), heights = c(0.18, rep(1, length(rows))))
}
spot_cell <- function(img, what, sz = 1) {
  g <- switch(what,
    HE         = SpatialDimPlot(seurat_obj, images = img, pt.size.factor = 0, crop = TRUE),
    Region     = SpatialDimPlot(seurat_obj, images = img, group.by = "region", cols = region_cols, crop = TRUE, pt.size.factor = get_pt(img) * sz, image.alpha = 0),
    TS         = SpatialDimPlot(seurat_obj, images = img, group.by = "TS", cols = c(ts_cols, bg), crop = TRUE, pt.size.factor = get_pt(img) * sz, image.alpha = 0, stroke = NA),
    Trajectory = SpatialDimPlot(seurat_obj, images = img, group.by = "Trajectory", cols = c(traj_cols, bg), crop = TRUE, pt.size.factor = get_pt(img) * sz, image.alpha = 0, stroke = NA),
    SpatialFeaturePlot(seurat_obj, images = img, features = what, pt.size.factor = get_pt(img) * sz, crop = TRUE, image.alpha = 0) +
      scale_fill_gradientn(colours = c("blue", "black", "yellow"), limits = c(-4, 4), oob = squish))
  ggrastr::rasterise(g + theme_void() + theme(legend.position = "none", plot.margin = margin(1, 1, 1, 1)), dpi = 300)
}


# Figure S11A — H&E / Region / TS / Trajectory grid ####
s11.A <- grid_of(c(HE = "H&E", Region = "Region", TS = "TS", Trajectory = "Trajectory"), function(img, r) spot_cell(img, r, sz = 0.55))
s11.A.leg <- grid.grabExpr(draw(packLegend(pk(region_cols, "Region"), pk(c(ts_cols, bg[c("Stroma", "Necrosis")]), "Transcriptomic stage"),
  pk(c(traj_cols, bg[c("Stroma", "Necrosis")]), "Trajectory"), row_gap = unit(4, "mm")), x = unit(0, "npc"), just = "left"))


# Figure S11B — Trajectory fraction per case, sorted by PBRM1-like fraction ####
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

s11.B <- ggplot(mutate(traj_summary, case_id = factor(case_id, levels = case_order)), aes(case_id, proportion, fill = Trajectory)) +
  geom_col(width = 0.75, color = "black", linewidth = 0.2) +
  scale_fill_manual(values = c(traj_cols, Other = "gray90"), name = NULL) +
  scale_x_discrete(labels = case_lab) + scale_y_continuous(labels = percent, expand = c(0, 0)) +
  labs(x = NULL, y = "Fraction of spots") + th +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), legend.position = "bottom")


# Figure S11C — TS by region (CC vs Sarc) per case, chi-square ####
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
print(dplyr::select(chi_symbols, case_id, p.value, symbol))
write_csv(dplyr::select(chi_symbols, case_id, p.value), here(output.path, "figS11C_chisq_by_case.csv"))

plot_data <- stats_data %>%
  group_by(case_id, region, TS) %>%
  tally() %>%
  group_by(case_id, region) %>%
  mutate(proportion = n / sum(n)) %>%
  ungroup()

s11.C <- ggplot(plot_data, aes(region, proportion, fill = TS)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.2) +
  geom_text(data = chi_symbols, aes(x = 1.5, y = 1.08, label = symbol), inherit.aes = FALSE, size = pt8, family = "Arial") +
  facet_wrap(~ case_id, nrow = 2, labeller = as_labeller(case_lab)) +
  scale_fill_manual(values = ts_cols, name = NULL, breaks = names(ts_cols)) +
  scale_y_continuous(labels = percent, limits = c(0, 1.15), breaks = seq(0, 1, 0.5), expand = c(0, 0)) +
  labs(x = NULL, y = "Fraction of spots") + th + theme(legend.position = "bottom")


# Figure S11D — Pairwise utilization scatter matrix (R1, R2, R4, R3, MP-Prolif) ####
meta <- as.data.frame(seurat_obj@meta.data)
ctps_of_interest <- c("R1", "R2", "R4", "R3", "MP-Prolif")
util_cols <- c(Neither = "gray85", "x-axis CTP only" = "#377eb8", "y-axis CTP only" = "#e41a1c", Both = "#984ea3")

generate_subplot <- function(data, x_col_name, y_col_name, threshold = 2.5) {
  df_long <- data %>%
    transmute(X_val = .data[[x_col_name]], Y_val = .data[[y_col_name]],
              X_util = .data[[paste0(x_col_name, "_util")]], Y_util = .data[[paste0(y_col_name, "_util")]]) %>%
    mutate(Group = case_when(X_util == 1 & Y_util == 1 ~ "Both",
                             X_util == 1               ~ "x-axis CTP only",
                             Y_util == 1               ~ "y-axis CTP only",
                             TRUE                      ~ "Neither"),
           Group = factor(Group, levels = names(util_cols))) %>%
    arrange(Group)
  fisher_res <- fisher.test(table(factor(df_long$X_util, levels = c(0, 1)), factor(df_long$Y_util, levels = c(0, 1))))
  stats_label <- sprintf("OR = %.2g\np %s", fisher_res$estimate,
                         if (fisher_res$p.value < 0.001) "< 0.001" else paste("=", signif(fisher_res$p.value, 2)))
  ggplot(df_long, aes(X_val, Y_val, color = Group)) +
    scattermore::geom_scattermore(pointsize = 2.6, alpha = 0.8, pixels = c(500, 500)) +
    geom_vline(xintercept = threshold, linetype = "dashed", color = "gray40", linewidth = 0.25) +
    geom_hline(yintercept = threshold, linetype = "dashed", color = "gray40", linewidth = 0.25) +
    annotate("text", x = Inf, y = Inf, hjust = 1.05, vjust = 1.2, size = pt8, family = "Arial", lineheight = 0.9, label = stats_label) +
    scale_color_manual(values = util_cols, guide = "none") +
    scale_x_continuous(breaks = pretty_breaks(3)) +
    scale_y_continuous(breaks = pretty_breaks(3), expand = expansion(mult = c(0.05, 0.35))) +
    labs(x = x_col_name, y = y_col_name) + th +
    theme(panel.border = element_rect(fill = NA, linewidth = 0.3), axis.line = element_blank())
}

n_vars <- length(ctps_of_interest)
matrix_plots <- list()
for (row_idx in 2:n_vars) {
  for (col_idx in 1:(n_vars - 1)) {
    if (col_idx < row_idx) {
      p <- generate_subplot(meta, ctps_of_interest[col_idx], ctps_of_interest[row_idx])
      if (row_idx < n_vars) p <- p + theme(axis.title.x = element_blank())
      if (col_idx > 1)      p <- p + theme(axis.title.y = element_blank())
      matrix_plots[[length(matrix_plots) + 1]] <- p
    } else {
      matrix_plots[[length(matrix_plots) + 1]] <- plot_spacer()
    }
  }
}
d.leg <- ggpubr::as_ggplot(ggpubr::get_legend(
  ggplot(tibble(g = factor(names(util_cols), names(util_cols))), aes(1, 1, color = g)) + geom_point(size = 2) +
    scale_color_manual(values = util_cols, name = "Utilization") + th))
s11.D <- (wrap_plots(matrix_plots, ncol = n_vars - 1) | d.leg) + plot_layout(widths = c(4.4, 1.1))


# Figure S12 — CTPscore grid ####
s12 <- grid_of(c(HE = "H&E", Region = "Region", R1 = "R1", R2 = "R2", R4 = "R4", R3 = "R3", "MP-Prolif" = "MP-Prolif"), function(img, r) spot_cell(img, r, sz = 0.55))
s12.leg <- grid.grabExpr(draw(packLegend(pk(region_cols, "Region"),
  do.call(Legend, c(list(col_fun = circlize::colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow")), title = "CTPscore",
                         at = c(-4, 0, 4), legend_height = unit(18, "mm")), lp)), row_gap = unit(5, "mm")), x = unit(0, "npc"), just = "left"))


# Save panels (grobs for spatial panels: plot objects would carry the Seurat object) ####
saveRDS(list(A = patchworkGrob(s11.A), A.leg = s11.A.leg, B = s11.B, C = s11.C, D = patchworkGrob(s11.D)),
        here(output.path, "FigS11_panels.rds"))
saveRDS(list(grid = patchworkGrob(s12), leg = s12.leg), here(output.path, "FigS12_panels.rds"))

sessionInfo()

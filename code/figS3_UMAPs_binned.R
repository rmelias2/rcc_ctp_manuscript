#' ---
#' title: Figure S3 — Binarized scRNA-seq UMAP grid (FDR-significant CTP cells)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Per-cell binary-significant CTP UMAP grid: cell-type row + 17 CTP
#' rows × 3 datasets. Cells with z > 0 and BH-adjusted (within-CTP)
#' p < 0.05 are colored red; all others are grey.

library(here)
library(tidyverse)
library(patchwork)
library(ggrastr)

here::i_am("code/figS3_UMAPs_binned.R")
output.path <- here("output/figS3_UMAPs_binned")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
li.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"))
zhang.meta <- read_rds(here("output/3.03_score_ctps_scrna/Zhang/ctp.meta.rds"))
al.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Alchahin/ctp.meta.rds"))


# Orderings ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "TME-Stroma", "TME-Endo", "TME-Myelo", "TME-Tcell",
               "B-RenEpi", "B-Epi",
               "MP-Prolif", "MP-Cilia", "MP-Unch", "MP-Trans", "MP-Ychr")
cell.cols <- c("RCC" = "#6A3D9A", "B-Epi" = "#E69F00",
               "Myeloid/APC" = "#009E73", "T/NK" = "#F0E442",
               "B-cell" = "cyan", "Stromal" = "blue3", "Endothelial" = "red3")


# Add per-CTP FDR-adjusted p column ####
add_fdr <- function(df, ctps) {
  for (ctp in ctps) {
    z <- df[[ctp]]
    p <- pnorm(-abs(z))
    df[[paste0(ctp, "_padj")]] <- p.adjust(p, method = "BH")
  }
  df
}

datasets <- list(Li = li.meta, Zhang = zhang.meta, Alchahin = al.meta) %>%
  map(~ .x %>%
        filter(!is.na(consolidated_celltype), consolidated_celltype != "Unk")) %>%
  map(~ add_fdr(.x, intersect(ctp.order, names(.x))))


# Plot helpers ####
panel_theme <- theme_void(base_size = 10) +
  theme(plot.margin     = unit(rep(1, 4), "mm"),
        plot.title      = element_text(hjust = 0.5, size = 10, face = "bold"),
        legend.position = "right")

plot_celltype <- function(df, name, pt = 0.15, alpha = 0.9) {
  ggplot(df, aes(umap1, umap2, color = consolidated_celltype)) +
    geom_point_rast(size = pt, alpha = alpha) +
    scale_color_manual(values = cell.cols, name = "Cell type", drop = FALSE) +
    coord_equal() + ggtitle(name) + panel_theme +
    guides(color = guide_legend(override.aes = list(size = 5)))
}

plot_ctp_sig <- function(df, ctp, alpha_fdr = 0.05, pt = 0.15, show_legend = FALSE) {
  z    <- df[[ctp]]
  padj <- df[[paste0(ctp, "_padj")]]
  sig  <- !is.na(z) & z > 0 & !is.na(padj) & padj < alpha_fdr
  df$CTP_sig <- factor(ifelse(sig, "sig", "n.s."), levels = c("n.s.", "sig"))
  ggplot(df, aes(umap1, umap2, color = CTP_sig)) +
    geom_point_rast(size = pt, alpha = 0.8) +
    scale_color_manual(values = c("n.s." = "grey85", "sig" = "#CB181D"),
                       name = "CTP",
                       guide = if (show_legend) guide_legend() else "none") +
    coord_equal() + panel_theme
}

make_row_label <- function(label) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label,
             angle = 90, size = 3.5, fontface = "bold") +
    theme_void()
}


# Build grid ####
row_celltype <- wrap_plots(imap(datasets, ~plot_celltype(.x, .y)), ncol = 3)

ctp_present <- intersect(ctp.order, names(datasets[[1]]))
rows_ctp_sig <- map(ctp_present, function(ctp) {
  plots <- imap(datasets, function(df, ds_name) {
    plot_ctp_sig(df, ctp, show_legend = ds_name == "Alchahin")
  })
  plots <- c(list(make_row_label(ctp)), plots)
  do.call(wrap_plots, c(plots, list(ncol = 4, widths = c(0.05, 1, 1, 1))))
})

big_plot <- wrap_plots(c(list(row_celltype), rows_ctp_sig), ncol = 3)

ggsave(here(output.path, "UMAP_CellTypes_and_CTPsig_binned.pdf"),
       plot = big_plot, bg = "white",
       width = 30,
       height = 2 + 2.2 * length(ctp_present) / 3,
       dpi = 450, device = cairo_pdf)

sessionInfo()

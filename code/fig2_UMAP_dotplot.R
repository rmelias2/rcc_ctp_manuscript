#' ---
#' title: Figure 2A/B — scRNA-seq UMAP grid (CTP z-scores) + cell-type × CTP dotplot
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: cell-type UMAP row + 17 per-CTP UMAP rows × 3 datasets,
#' colored by per-cell CTP z-score (clipped to [0, max(5, q99.5)]).
#' Panel B: cell-type × CTP dotplot showing Fisher OR (color) and
#' BH-adj p (size) per dataset, faceted by CTP.

library(here)
library(tidyverse)
library(scales)
library(patchwork)
library(ggrastr)

here::i_am("code/fig2_UMAP_dotplot.R")
output.path <- here("output/fig2_UMAP_dotplot")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
li.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"))
zhang.meta <- read_rds(here("output/3.03_score_ctps_scrna/Zhang/ctp.meta.rds"))
al.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Alchahin/ctp.meta.rds"))


# Canonical orderings ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "TME-Stroma", "TME-Endo", "TME-Myelo", "TME-Tcell",
               "B-RenEpi", "B-Epi",
               "MP-Prolif", "MP-Cilia", "MP-Unch", "MP-Trans", "MP-Ychr")
cell.order <- c("RCC", "B-Epi", "Myeloid/APC", "T/NK", "B-cell", "Stromal", "Endothelial")
cell.cols  <- c("RCC" = "#6A3D9A", "B-Epi" = "#E69F00",
                "Myeloid/APC" = "#009E73", "T/NK" = "#F0E442",
                "B-cell" = "cyan", "Stromal" = "blue3", "Endothelial" = "red3")


# Panel A — UMAP grid ####
datasets <- list(Li = li.meta, Zhang = zhang.meta, Alchahin = al.meta) %>%
  map(~ .x %>%
        filter(!is.na(consolidated_celltype), consolidated_celltype != "Unk"))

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

ctp_scale <- function(z_cap) {
  scale_color_gradientn(
    colours = c("gray90", "#FC9272", "#CB181D"),
    values  = scales::rescale(c(0, 5, z_cap), from = c(0, z_cap)),
    limits  = c(0, z_cap), oob = scales::squish, name = "CTP",
    guide   = guide_colorbar(barwidth = unit(0.15, "cm"),
                             barheight = unit(1.2, "cm"),
                             title.theme = element_text(size = 7, face = "bold"),
                             label.theme = element_text(size = 6))
  )
}

plot_ctp <- function(df, name, ctp, pt = 0.20, alpha = 0.9) {
  z     <- df[[ctp]]
  z_pos <- pmax(0, z, na.rm = FALSE)
  z_cap <- max(5, quantile(z_pos, 0.995, na.rm = TRUE))
  ggplot(df, aes(umap1, umap2)) +
    geom_point_rast(data = df[is.na(z) | z <= 0, ],
                    color = "grey90", size = pt, alpha = 0.6) +
    geom_point_rast(data = df[!is.na(z) & z > 0, ],
                    aes(color = z_pos[!is.na(z) & z > 0]),
                    size = pt, alpha = alpha) +
    ctp_scale(z_cap) + coord_equal() + panel_theme
}

make_row_label <- function(label) {
  ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = label,
             angle = 90, size = 3.5, fontface = "bold") +
    theme_void()
}

row_celltype <- wrap_plots(imap(datasets, ~plot_celltype(.x, .y)), ncol = 3)

ctp_present <- intersect(ctp.order, names(datasets[[1]]))
rows_ctp <- map(ctp_present, function(ctp) {
  plots <- imap(datasets, ~plot_ctp(.x, .y, ctp))
  plots <- c(list(make_row_label(ctp)), plots)
  do.call(wrap_plots, c(plots, list(ncol = 4, widths = c(0.05, 1, 1, 1))))
})

big_plot <- wrap_plots(c(list(row_celltype), rows_ctp), ncol = 3)

ggsave(here(output.path, "UMAP_CellTypes_and_CTPz.pdf"),
       plot = big_plot, bg = "white",
       width = 30,
       height = 2 + 2.2 * length(ctp_present) / 3,
       dpi = 450, device = cairo_pdf)


# Panel B — cell-type × CTP dotplot (uses 3.04_score_ctps_scrna_celltype_fisher Fisher CSVs) ####
fisher_dir <- here("output/3.04_score_ctps_scrna_celltype_fisher")

li    <- read_csv(file.path(fisher_dir, "Li_celltype_CTP_fisher.csv"),       show_col_types = FALSE) %>% mutate(dataset = "Li")
zh    <- read_csv(file.path(fisher_dir, "Zhang_celltype_CTP_fisher.csv"),    show_col_types = FALSE) %>% mutate(dataset = "Zh") %>% filter(cell_type != "Unk")
al    <- read_csv(file.path(fisher_dir, "Alchahin_celltype_CTP_fisher.csv"), show_col_types = FALSE) %>% mutate(dataset = "Al") %>% filter(cell_type != "Unk")

full <- bind_rows(li, zh, al) %>%
  mutate(fdr.bin = case_when(adj.p < 5e-15 ~ "<5e-100",
                             adj.p < 5e-5  ~ "<5e-25",
                             adj.p < 5e-2  ~ "<5e-02",
                             TRUE          ~ "n.s."),
         fdr.bin = factor(fdr.bin,
                          levels = c("<5e-100", "<5e-25", "<5e-02", "n.s.")))

cell.dot.order <- c("RCC", "B-Epi", "Endothelial", "Stromal",
                    "Myeloid/APC", "T/NK", "B-cell", "Other")

full2 <- full %>%
  mutate(dataset   = factor(dataset, levels = c("Li", "Zh", "Al")),
         CTP       = factor(CTP, levels = ctp.order),
         cell_type = factor(cell_type, levels = rev(cell.dot.order)))

p <- ggplot(full2, aes(x = dataset, y = cell_type)) +
  geom_point(aes(size = fdr.bin, color = viz_logor_cap)) +
  scale_size_manual(name = "FDR",
                    values = c("n.s." = 0.1, "<5e-02" = 0.5, "<5e-25" = 1, "<5e-100" = 2),
                    labels = c("≤5e-100", "≤5e-25", "≤5e-02", "n.s."),
                    guide = guide_legend(keywidth = unit(0.3, "cm"),
                                         keyheight = unit(0.3, "cm"),
                                         title.theme = element_text(size = 8),
                                         label.theme = element_text(size = 6))) +
  scale_color_gradient2(name = "Log Odds Ratio",
                        low = "blue", mid = "white", high = "red",
                        midpoint = 0, limits = c(-8, 8), oob = squish,
                        guide = guide_colorbar(barwidth = unit(0.3, "cm"),
                                               barheight = unit(2, "cm"),
                                               title.theme = element_text(size = 8),
                                               label.theme = element_text(size = 6))) +
  facet_wrap(~CTP, nrow = 1, scales = "free_x", strip.position = "top") +
  scale_x_discrete(position = "bottom") +
  theme_minimal() +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1, size = 6),
        axis.ticks.x     = element_blank(),
        strip.placement  = "outside",
        strip.background = element_blank(),
        strip.text.x     = element_text(angle = -45, hjust = 1.2, vjust = 1,
                                        size = 6, face = "bold"),
        panel.spacing.x  = unit(0.1, "cm"),
        panel.border     = element_rect(color = "black", fill = NA),
        panel.grid       = element_blank(),
        axis.title       = element_blank()) +
  labs(y = NULL)

ggsave(here(output.path, "CTP_scRNAseq_dotplot.pdf"),
       plot = p, width = 7, height = 2)

sessionInfo()

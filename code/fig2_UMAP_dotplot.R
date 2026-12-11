#' ---
#' title: Figure 2B/C — scRNA-seq cell-type × CTP tile + Li UMAPs
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel B: cell type × CTP tile, median Fisher log OR (color) and median
#' percent of cells utilizing the CTP (size) across the three datasets.
#' Panel C: Li cell type + R2, TME-Tcell, MP-Trans utilization UMAPs
#' (per-cell CTP utilization from 3.03).

library(here)
library(tidyverse)
library(patchwork)
library(ggrastr)
library(ComplexHeatmap)
library(circlize)

here::i_am("code/fig2_UMAP_dotplot.R")
output.path <- here("output/fig2/fig2_UMAP_dotplot")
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
cell.cols  <- c("RCC" = "#6A3D9A", "B-Epi" = "#E69F00",
                "Myeloid/APC" = "#009E73", "T/NK" = "#F0E442",
                "B-cell" = "cyan", "Stromal" = "blue3", "Endothelial" = "red3")


# Datasets (per-cell CTP utilization from 3.03) ####
datasets <- list(Li = li.meta, Zhang = zhang.meta, Alchahin = al.meta) %>%
  map(~ .x %>%
        filter(!is.na(consolidated_celltype), consolidated_celltype != "Unk"))

panel_theme <- theme_void(base_size = 10) +
  theme(plot.margin     = unit(rep(1, 4), "mm"),
        plot.title      = element_text(hjust = 0.5, size = 10, face = "bold"),
        legend.position = "right")



# Fisher results (3.04_score_ctps_scrna_celltype_fisher) ####
fisher_dir <- here("output/3.04_score_ctps_scrna_celltype_fisher")

li    <- read_csv(file.path(fisher_dir, "Li_celltype_CTP_fisher.csv"),       show_col_types = FALSE) %>% mutate(dataset = "Li")
zh    <- read_csv(file.path(fisher_dir, "Zhang_celltype_CTP_fisher.csv"),    show_col_types = FALSE) %>% mutate(dataset = "Zha") %>% filter(cell_type != "Unk")
al    <- read_csv(file.path(fisher_dir, "Alchahin_celltype_CTP_fisher.csv"), show_col_types = FALSE) %>% mutate(dataset = "Al") %>% filter(cell_type != "Unk")

full <- bind_rows(li, zh, al)

cell.dot.order <- c("RCC", "Stromal", "Endothelial",
                    "Myeloid/APC", "T/NK", "B-cell", "B-Epi", "Other")

full2 <- full %>%
  mutate(dataset   = factor(dataset, levels = c("Li", "Zha", "Al")),
         CTP       = factor(CTP, levels = ctp.order),
         cell_type = factor(cell_type, levels = cell.dot.order),
         pct_on    = 100 * a / (a + c))


# UMAP panel settings ####
main.ctps <- c("R2", "TME-Tcell", "MP-Trans")
box_theme <- theme(panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
                   plot.title   = element_text(hjust = 0.5, size = 8, face = "bold",
                                               margin = margin(b = 1)),
                   plot.margin  = unit(rep(0.5, 4), "mm"),
                   aspect.ratio = 1)


# Panel B (Figure 2) — compartment × CTP dot tile, median across datasets ####
fig2.ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                    "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                    "B-Epi", "B-RenEpi",
                    "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
fig2.class <- factor(str_extract(fig2.ctp.order, "^[A-Z]+"), levels = c("R", "TME", "B", "MP"))
comp.order <- c("RCC", "Stromal", "Endothelial", "Myeloid/APC", "T/NK", "B-cell", "B-Epi")

comp.sum <- full2 %>%
  group_by(cell_type, CTP) %>%
  summarise(median_logor = median(viz_logor_cap), median_pct = median(pct_on),
            n_datasets = n(), .groups = "drop")
write_csv(comp.sum, here(output.path, "Fig2B_compartment_summary.csv"))

to_mat <- function(v) {
  comp.sum %>% mutate(cell_type = as.character(cell_type), CTP = as.character(CTP)) %>%
    dplyr::select(cell_type, CTP, all_of(v)) %>%
    pivot_wider(names_from = CTP, values_from = all_of(v)) %>%
    column_to_rownames("cell_type") %>% as.matrix() %>% .[comp.order, fig2.ctp.order]
}
or.mat  <- to_mat("median_logor")
pct.mat <- to_mat("median_pct")
rownames(or.mat) <- recode(rownames(or.mat), "B-Epi" = "Benign-Epi")

or_col <- colorRamp2(c(-8, 0, 8), c("blue", "white", "red"))
max.r  <- 1.7

hB <- Heatmap(
  or.mat,
  name              = "panelB",
  col               = or_col,
  rect_gp           = gpar(type = "none"),
  cell_fun          = local({
    pct.mat <- pct.mat; max.r <- max.r
    function(j, i, x, y, w, h, fill) {
      grid.rect(x, y, w, h, gp = gpar(col = "gray60", fill = "white", lwd = 0.5))
      grid.circle(x, y, r = unit(max.r * sqrt(min(pct.mat[i, j], 100) / 100), "mm"),
                  gp = gpar(fill = fill, col = NA))
    }
  }),
  column_split      = fig2.class,
  column_title      = NULL,
  column_gap        = unit(1, "mm"),
  cluster_rows      = FALSE,
  cluster_columns   = FALSE,
  width             = unit(4 * ncol(or.mat), "mm"),
  height            = unit(3.5 * nrow(or.mat), "mm"),
  row_names_side    = "left",
  row_names_gp      = gpar(fontsize = 8),
  column_names_gp   = gpar(fontsize = 8),
  column_names_rot  = 45,
  show_heatmap_legend = FALSE
)

lgdB <- list(
  Legend(col_fun = or_col, title = "Log odds ratio", at = c(-8, 0, 8), labels = c("\u2264-8", "0", "\u22658"),
         title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8),
         grid_width = unit(3, "mm"), grid_height = unit(3, "mm")),
  Legend(labels = c("5", "25", "50"), title = "% cells", title_position = "leftcenter-rot", type = "points", pch = 16,
         size = unit(2 * max.r * sqrt(c(5, 25, 50) / 100), "mm"), legend_gp = gpar(col = "gray30"),
         background = NA, grid_width = unit(4, "mm"), grid_height = unit(4, "mm"),
         title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8))
)

base::saveRDS(list(ht = hB, lgd = lgdB), here(output.path, "Fig2B_panel.rds"))


# Panel C (Figure 2) — Li cell type + R2, TME-Tcell, MP-Trans utilization, one column ####
li.df <- datasets$Li
p_li_ct <- ggplot(li.df, aes(umap1, umap2, color = consolidated_celltype)) +
  geom_point_rast(size = 0.05, alpha = 0.9, shape = 16, stroke = 0) +
  scale_color_manual(values = cell.cols, name = "Cell type", drop = FALSE,
                     breaks = intersect(cell.dot.order, names(cell.cols)),
                     labels = function(x) recode(x, "B-Epi" = "Benign-Epi")) +
  guides(color = guide_legend(ncol = 2, override.aes = list(size = 2))) +
  panel_theme + box_theme + ggtitle("Cell type")
p_li_util <- map(main.ctps, function(ctp) {
  li.df$CTP_util <- factor(if_else(li.df[[paste0(ctp, "_util")]], "Significant", "Not Significant"),
                           levels = c("Significant", "Not Significant"))
  ggplot(arrange(li.df, desc(CTP_util)), aes(umap1, umap2, color = CTP_util)) +
    geom_point_rast(size = 0.05, alpha = 0.8, shape = 16, stroke = 0) +
    scale_color_manual(values = c("Significant" = "#CB181D", "Not Significant" = "grey85"),
                       name = "CTP utilization", drop = FALSE,
                       guide = guide_legend(ncol = 1, override.aes = list(size = 2))) +
    panel_theme + box_theme + ggtitle(ctp)
})
panelC <- wrap_plots(c(list(p_li_ct), p_li_util), ncol = 1) &
  theme(legend.position = "none")

ct.breaks <- intersect(cell.dot.order, names(cell.cols))
lgdC <- list(
  Legend(labels = recode(ct.breaks, "B-Epi" = "Benign-Epi"), title = "Cell type", type = "points", pch = 16,
         legend_gp = gpar(col = cell.cols[ct.breaks]), background = NA,
         title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8)),
  Legend(labels = c("Significant", "Not significant"), title = "CTP utilization", type = "points", pch = 16,
         legend_gp = gpar(col = c("#CB181D", "grey85")), background = NA,
         title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8))
)

saveRDS(list(plot = panelC, lgd = lgdC), here(output.path, "Fig2C_panel.rds"))

sessionInfo()

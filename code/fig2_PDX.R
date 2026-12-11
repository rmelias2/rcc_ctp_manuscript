#' ---
#' title: Figure 2D/E — CTP utilization in normal kidney, tumors and tumorgrafts
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel D: % utilizing each CTP in normal kidney, tumors and tumorgrafts (UTSW).
#' Panel E: example CTPs across normal / tumor / tumorgraft, Fisher's exact test on utilization.
#' Supplement: all CTPs across normal / tumor / tumorgraft (Fig S5).

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ComplexHeatmap)
library(circlize)
library(ggpubr)

set.seed(123)

here::i_am("code/fig2_PDX.R")
output.path <- here("output/fig2/fig2_PDX")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
util.all <- readRDS(here("output/3.02_score_ctps_pdx/pdx_util.rds"))
rownames(util.all) <- sub("_util$", "", rownames(util.all))


# Panel D (Figure 2) — normal / tumor / tumorgraft tile ####
fig2.ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                    "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                    "B-Epi", "B-RenEpi",
                    "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
fig2.class <- factor(str_extract(fig2.ctp.order, "^[A-Z]+"), levels = c("R", "TME", "B", "MP"))
group.levels <- c("Normal", "Tumor", "Tumorgraft")

z.all <- readRDS(here("output/3.02_score_ctps_pdx/pdx_zscores.rds"))
tg.meta <- readRDS(here("output/1.07_dataprep_pdx_utsw_tg/tg_meta.rds"))

tile.meta <- tg.meta %>%
  filter(sample_label %in% colnames(z.all)) %>%
  mutate(group = factor(group, levels = group.levels))
stopifnot(nrow(tile.meta) == ncol(z.all))
print(count(tile.meta, group))

tile.long <- as.data.frame(t(z.all[fig2.ctp.order, tile.meta$sample_label])) %>%
  mutate(sample = tile.meta$sample_label, group = tile.meta$group, subtype = tile.meta$subtype) %>%
  pivot_longer(-c(sample, group, subtype), names_to = "CTP", values_to = "z") %>%
  mutate(on = util.all[cbind(CTP, sample)] == 1)

tile.sum <- tile.long %>%
  group_by(group, CTP) %>%
  summarise(median_z = median(z), frac_on = mean(on), n = n(), .groups = "drop")

fisher_p <- function(tissue) {
  tile.long %>%
    filter(group == tissue) %>%
    group_by(CTP) %>%
    summarise(p = fisher.test(table(subtype, factor(on, levels = c(TRUE, FALSE))))$p.value, .groups = "drop")
}
cc.test <- full_join(fisher_p("Tumor") %>% dplyr::rename(fisher_p_tumor_cc_vs_ncc = p),
                     fisher_p("Tumorgraft") %>% dplyr::rename(fisher_p_TG_cc_vs_ncc = p), by = "CTP")

write_csv(left_join(tile.sum, cc.test, by = "CTP"), here(output.path, "Fig2D_tile_summary.csv"))

frac.mat <- tile.sum %>% dplyr::select(group, CTP, frac_on) %>%
  pivot_wider(names_from = CTP, values_from = frac_on) %>%
  column_to_rownames("group") %>% as.matrix() %>% .[group.levels, fig2.ctp.order]

frac_col <- colorRamp2(c(0, 1), c("white", "#B2182B"))

hD <- Heatmap(
  frac.mat,
  name              = "panelD",
  col               = frac_col,
  rect_gp           = gpar(col = "gray60", lwd = 0.5),
  cell_fun          = local({
    frac.mat <- frac.mat
    function(j, i, x, y, w, h, fill) {
      v <- round(100 * frac.mat[i, j])
      if (v > 0) grid.text(v, x, y, gp = gpar(fontsize = 7, col = if (frac.mat[i, j] > 0.55) "white" else "black"))
    }
  }),
  column_split      = fig2.class,
  column_title      = NULL,
  column_gap        = unit(1, "mm"),
  cluster_rows      = FALSE,
  cluster_columns   = FALSE,
  width             = unit(4 * ncol(frac.mat), "mm"),
  height            = unit(3.5 * nrow(frac.mat), "mm"),
  row_names_side    = "left",
  row_names_gp      = gpar(fontsize = 8),
  column_names_gp   = gpar(fontsize = 8),
  column_names_rot  = 45,
  right_annotation  = rowAnnotation(n = anno_text(paste0("n = ", table(tile.meta$group)[group.levels]),
                                                  gp = gpar(fontsize = 7, col = "gray40"))),
  show_heatmap_legend = FALSE
)

lgdD <- list(
  Legend(col_fun = frac_col, title = "% utilizing", at = c(0, 0.5, 1), labels = c("0", "50", "100"),
         title_gp = gpar(fontsize = 8, fontface = "bold"), labels_gp = gpar(fontsize = 8),
         grid_width = unit(3, "mm"), grid_height = unit(3, "mm"))
)

base::saveRDS(list(ht = hD, lgd = lgdD), here(output.path, "Fig2D_panel.rds"))

# Panel E (Figure 2) — example CTPs across normal / tumor / tumorgraft, one column ####
e.ctps <- c("B-RenEpi", "R2", "TME-Endo", "MP-Prolif")
e.df <- tile.long %>%
  filter(CTP %in% e.ctps) %>%
  mutate(CTP = factor(CTP, levels = e.ctps))

pair_fisher <- function(g1, g2) {
  e.df %>% filter(group %in% c(g1, g2)) %>% group_by(CTP) %>%
    summarise(p = fisher.test(table(droplevels(group), factor(on, levels = c(TRUE, FALSE))))$p.value,
              .groups = "drop") %>%
    mutate(group1 = g1, group2 = g2)
}
e.test <- bind_rows(pair_fisher("Normal", "Tumor"), pair_fisher("Tumor", "Tumorgraft")) %>%
  left_join(e.df %>% group_by(CTP) %>% summarise(top = max(z), rng = max(z) - min(z)), by = "CTP") %>%
  mutate(y.position = top + rng * if_else(group1 == "Normal", 0.08, 0.22),
         label = as.character(symnum(p, corr = FALSE, na = FALSE, cutpoints = c(0, 1e-4, 1e-3, 0.01, 0.05, 1),
                                     symbols = c("****", "***", "**", "*", "ns"))))
print(dplyr::select(e.test, CTP, group1, group2, p, label))
write_csv(e.test, here(output.path, "Fig2E_fisher_utilization.csv"))

gE <- ggplot(e.df, aes(x = group, y = z)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               color = "black", fill = "white") +
  geom_point(aes(color = on), size = 0.4, alpha = 0.6,
             position = position_jitter(width = 0.15, seed = 1)) +
  scale_color_manual(values = c("TRUE" = "#CB181D", "FALSE" = "grey70"),
                     labels = c("FALSE" = "n.s.", "TRUE" = "sig"),
                     name   = "CTP utilization") +
  geom_bracket(data = e.test, aes(xmin = group1, xmax = group2, y.position = y.position, label = label),
               inherit.aes = FALSE, label.size = 8 / .pt, tip.length = 0.02, size = 0.3) +
  facet_wrap(~CTP, scales = "free_y", ncol = 1, strip.position = "top") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  theme_bw(base_size = 8) +
  theme(panel.grid       = element_blank(),
        axis.title       = element_blank(),
        axis.text        = element_text(size = 8),
        axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold"),
        legend.position  = "bottom",
        legend.direction = "vertical",
        legend.key.size  = unit(0.25, "cm"),
        legend.text      = element_text(size = 8),
        legend.title     = element_text(size = 8, face = "bold"),
        legend.margin    = margin(0, 0, 0, 0),
        panel.spacing    = unit(0.3, "lines"),
        plot.margin      = margin(1, 1, 1, 1, "mm")) +
  coord_cartesian(clip = "off")

base::saveRDS(gE, here(output.path, "Fig2E_panel.rds"))

# Supplement — all CTPs across normal / tumor / tumorgraft ####
s4.df <- tile.long %>% mutate(CTP = factor(CTP, levels = fig2.ctp.order))

s4.test <- map_dfr(list(c("Normal", "Tumor"), c("Tumor", "Tumorgraft")), function(g) {
  s4.df %>% filter(group %in% g) %>% group_by(CTP) %>%
    summarise(p = fisher.test(table(droplevels(group), factor(on, levels = c(TRUE, FALSE))))$p.value,
              .groups = "drop") %>%
    mutate(group1 = g[1], group2 = g[2])
}) %>%
  left_join(s4.df %>% group_by(CTP) %>% summarise(top = max(z), rng = max(z) - min(z)), by = "CTP") %>%
  mutate(y.position = top + rng * if_else(group1 == "Normal", 0.08, 0.24),
         label = as.character(symnum(p, corr = FALSE, na = FALSE, cutpoints = c(0, 1e-4, 1e-3, 0.01, 0.05, 1),
                                     symbols = c("****", "***", "**", "*", "ns"))))
write_csv(dplyr::select(s4.test, CTP, group1, group2, p, label), here(output.path, "FigS_tissue_all_CTPs_fisher.csv"))

gS4 <- ggplot(s4.df, aes(x = group, y = z)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               color = "black", fill = "white") +
  geom_point(aes(color = on), size = 0.2, alpha = 0.5,
             position = position_jitter(width = 0.15, seed = 1)) +
  scale_color_manual(values = c("TRUE" = "#CB181D", "FALSE" = "grey70"),
                     labels = c("FALSE" = "Not significant", "TRUE" = "Significant"),
                     name   = "CTP utilization") +
  geom_bracket(data = s4.test, aes(xmin = group1, xmax = group2, y.position = y.position, label = label),
               inherit.aes = FALSE, label.size = 8 / .pt, tip.length = 0.02, size = 0.25, vjust = 0.3) +
  facet_wrap(~CTP, scales = "free_y", ncol = 6) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  theme_bw(base_size = 8) +
  theme(panel.grid       = element_blank(),
        axis.title       = element_blank(),
        axis.text        = element_text(size = 8),
        axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold", margin = margin(1, 0, 1, 0)),
        legend.position  = "bottom",
        legend.key.size  = unit(0.25, "cm"),
        legend.text      = element_text(size = 8),
        legend.title     = element_text(size = 8, face = "bold"),
        legend.margin    = margin(0, 0, 0, 0),
        panel.spacing    = unit(0.25, "lines"),
        plot.margin      = margin(1, 1, 1, 1, "mm")) +
  coord_cartesian(clip = "off")

base::saveRDS(gS4, here(output.path, "FigS_tissue_all_CTPs_panel.rds"))

sessionInfo()

#' ---
#' title: Figure 4 — CTP trajectory panels
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: DC1-DC3 (3.08) projected at a fixed camera, colored by
#'          transcriptomic stage (TS) and trajectory (3.01 calls).
#' Panel B: % altered (and % grade 3/4, TCGA) by TS within each trajectory;
#'          logistic model with TS (ordinal) + trajectory.
#' Panel C: Top-100 marker genes for R1, R2, R4, R3, MP-Prolif, columns
#'          ordered by pseudotime within trajectory; pseudotime, TS,
#'          trajectory, CTPscore and alteration tracks.
#' Panel D: % utilizing each TME CTP (95% CI) by TS within each trajectory;
#'          logistic model with TS (ordinal) + trajectory.
#' Panels are assembled in fig4.R.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(scales)
library(ComplexHeatmap)
library(circlize)
library(viridisLite)
library(patchwork)
library(ggh4x)

set.seed(123)

here::i_am("code/fig4_trajectory.R")
output.path <- here("output/fig4/fig4_trajectory")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/project_view.R"))
source(here("code/functions/first_tcga_sample.R"))


# Inputs ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rownames(se) <- rowData(se)$SYMBOL

mut.mat    <- read_rds(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
pseudotime <- read_csv(here("output/3.08_compute_ctp_pseudotime/pseudotime.csv"), show_col_types = FALSE)
CTPscore   <- read_rds(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
CTPutil    <- read_rds(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
calls      <- read_rds(here("output/3.01_score_ctps_bulk/CTP_calls.rds"))
tcga.meta  <- read_tsv(here("output/1.01_dataprep_bulk_TCGA/TCGA.meta.tsv"), show_col_types = FALSE)

ts.cols   <- c("Early" = "darkgreen", "Intermediate" = "orange", "Late" = "red")
traj.cols <- c("BAP1-like" = "blue", "PBRM1-like" = "brown")
tme       <- c("TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma")

ps <- pseudotime %>%
  left_join(dplyr::select(calls, sampleID, TS, Trajectory), by = "sampleID") %>%
  left_join(dplyr::select(tcga.meta, sampleID, tumor_grade), by = "sampleID") %>%
  mutate(TS = factor(TS, levels = names(ts.cols)), Trajectory = factor(Trajectory, levels = names(traj.cols)))
stopifnot(!anyNA(ps$TS), !anyNA(ps$Trajectory), all(ps$Trajectory == if_else(ps$R2 > ps$R4, "PBRM1-like", "BAP1-like")))
cat("Trajectory cohort:", nrow(ps), "tumors\n")
print(table(ps$Trajectory, ps$TS))

# DC1 oriented so R1 is low; camera chosen interactively (plotly, orthographic)
dc1.sign <- -sign(cor(ps$DC1, ps$R1))
pv <- project_view(cbind(dc1.sign * ps$DC1, ps$DC2, ps$DC3), eye = c(0.6, -1.9, 1.2))
ps <- bind_cols(ps, pv$xy)
write_csv(dplyr::select(ps, sampleID, DC1, DC2, DC3, DPT1, sx, sy, TS, Trajectory), here(output.path, "fig4A_projection.csv"))

th <- theme_classic(base_size = 8) +
  theme(text = element_text(size = 8, color = "black"), axis.text = element_text(size = 8, color = "black"),
        legend.text = element_text(size = 8), legend.title = element_text(size = 8),
        legend.key.size = unit(3, "mm"), strip.background = element_blank(),
        strip.text = element_text(size = 8, face = "bold"), plot.margin = margin(2, 2, 2, 2))
proj.th <- theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                 legend.position = "bottom", plot.title = element_text(size = 8, face = "bold", hjust = 0.5, vjust = 0))
axis_key <- function(key) {
  list(geom_segment(data = key, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE, linewidth = 0.4,
                    arrow = arrow(length = unit(1.3, "mm"), type = "closed")),
       geom_text(data = key, aes(x = lx, y = ly, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE,
                 size = 8 / .pt, fontface = "bold"))
}
fmt_p <- function(p) ifelse(p < 0.001, sprintf("%.0e", p), ifelse(p < 0.01, sprintf("%.3f", p), sprintf("%.2f", p)))


# Panel A — TS and trajectory in DC1-DC3 ####
ps.rand <- ps[sample(nrow(ps)), ]
proj_cat <- function(col, vals, ttl) {
  ggplot(ps.rand, aes(sx, sy, color = .data[[col]])) + axis_key(pv$key) + geom_point(size = 0.3, alpha = 0.85) +
    scale_color_manual(values = vals, name = NULL) + coord_equal(clip = "off") + labs(title = ttl, x = NULL, y = NULL) +
    th + proj.th + guides(color = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1)))
}
pA <- proj_cat("TS", ts.cols, "Transcriptomic\nstage") | proj_cat("Trajectory", traj.cols, "Trajectory") + plot_layout(widths = c(1.15, 1))
saveRDS(pA, here(output.path, "Fig4A_panel.rds"))


# Panel B — alterations and grade by TS x trajectory ####
genes <- c("VHL", "PBRM1", "BAP1", "SETD2", "PTEN", "TSC1", "TP53", "CDKN2A")
group <- c(VHL = "Truncal", PBRM1 = "Branch", BAP1 = "Branch", SETD2 = "Branch",
           PTEN = "Late", TSC1 = "Late", TP53 = "Late", CDKN2A = "Late", `Grade 3/4` = "Grade")
b.df <- ps %>%
  first_tcga_sample() %>%
  left_join(as.data.frame(t(mut.mat[genes, ])) %>% rownames_to_column("sampleID"), by = "sampleID") %>%
  mutate(`Grade 3/4` = case_when(tumor_grade %in% c("G3", "G4") ~ "Alt",
                                 tumor_grade %in% c("G1", "G2") ~ "Wt", .default = NA))
b.res <- map_dfr(names(group), function(fe) {
  x <- b.df %>% filter(!is.na(.data[[fe]])) %>% mutate(y = .data[[fe]] == "Alt")
  m <- summary(glm(y ~ as.numeric(TS) + Trajectory, family = binomial, data = x))$coefficients
  x %>% group_by(Trajectory, TS) %>% summarise(n = n(), n_alt = sum(y), pct = 100 * mean(y), .groups = "drop") %>%
    mutate(feature = fe, N = nrow(x), p_TS = m[2, 4], p_traj = m[3, 4])
}) %>%
  mutate(feature = factor(feature, levels = rev(names(group))),
         group   = factor(group[as.character(feature)], levels = c("Truncal", "Branch", "Late", "Grade")))
write_csv(b.res, here(output.path, "fig4B_alteration_by_TS_trajectory.csv"))

grid.th <- th + theme(axis.title = element_blank(), strip.text.y = element_blank(), panel.spacing.y = unit(1, "mm"))
ts.lab  <- c(Early = "E", Intermediate = "I", Late = "L")
pB.tile <- ggplot(b.res, aes(TS, feature)) +
  geom_tile(aes(fill = pct), color = "gray60", linewidth = 0.25) +
  geom_text(aes(label = round(pct), color = pct > 45), size = 8 / .pt, show.legend = FALSE) +
  scale_color_manual(values = c(`FALSE` = "black", `TRUE` = "white")) +
  scale_fill_gradientn(colors = c("white", "#C7E9C0", "#74C476", "#238B45", "#00441B"), limits = c(0, 75), oob = squish,
                       breaks = c(0, 25, 50, 75), name = "% altered",
                       guide = guide_colorbar(barwidth = unit(2.5, "cm"), barheight = unit(2.5, "mm"), title.vjust = 0.8)) +
  scale_x_discrete(labels = ts.lab, expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  facet_grid2(group ~ Trajectory, scales = "free_y", space = "free_y",
              strip = strip_themed(background_x = elem_list_rect(fill = alpha(traj.cols, 0.25)))) +
  grid.th + theme(legend.position = "bottom")
pB.p <- b.res %>% distinct(feature, group, p_TS, p_traj) %>%
  pivot_longer(c(p_TS, p_traj), names_to = "test", values_to = "p") %>%
  mutate(test = recode(test, p_TS = "Stage", p_traj = "Traj."), p.lab = fmt_p(p), face = if_else(p < 0.05, "bold", "plain")) %>%
  ggplot(aes(test, feature, label = p.lab, fontface = face)) +
  geom_text(size = 8 / .pt) +
  facet_grid(group ~ "p", scales = "free_y", space = "free_y") +
  grid.th + theme(axis.text.y = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                  strip.text.y = element_text(angle = 0, hjust = 0))
pB <- pB.tile + pB.p + plot_layout(widths = c(2, 1.15))
saveRDS(pB, here(output.path, "Fig4B_panel.rds"))


# Panel C — pseudotime heatmap of top marker genes ####
of.interest <- c("R1", "R2", "R4", "R3", "MP-Prolif")
genes_of_interest <- rC3TP::ctp_weights[of.interest] %>% map(~ rownames(.x)[1:100])
df_genes <- tibble(CTP  = rep(names(genes_of_interest), lengths(genes_of_interest)),
                   gene = unlist(genes_of_interest, use.names = FALSE)) %>%
  filter(gene %in% rownames(se)) %>%
  mutate(CTP = factor(CTP, levels = of.interest))

hm <- ps %>% arrange(Trajectory, DPT1)
tumor.se <- se[, hm$sampleID]
subset   <- assays(tumor.se)[["log2tpm"]][df_genes$gene, ]

# Per-cohort z-scaling (preserves manuscript convention)
mat <- do.call(cbind, lapply(c("TCGA", "IM151", "JR101"), function(co) {
  t(scale(t(subset[, tumor.se$cohort == co])))
}))[, hm$sampleID]

col_fun        <- colorRamp2(c(-4, 0, 4), c("blue", "black", "yellow"))
hm.col         <- colorRamp2(c(-2, 0, 2), c("blue", "white", "red"))
pseudotime.col <- colorRamp2(seq(0, max(hm$DPT1), length.out = 50), viridis(50))
mut.cols       <- c("Alt" = "#D7191C", "Wt" = "gray90")
hm.genes       <- c("VHL", "PBRM1", "BAP1", "PTEN", "TSC1", "CDKN2A")
ctps           <- c("R1", "R2", "R4", "R3", "MP_Prolif")
ctp.lab        <- c(R1 = "R1", R2 = "R2", R4 = "R4", R3 = "R3", MP_Prolif = "MP-Prolif")

anno.df <- data.frame(Pseudotime = hm$DPT1, TS = as.character(hm$TS), Trajectory = as.character(hm$Trajectory),
                      setNames(as.data.frame(hm[, ctps]), ctp.lab[ctps]),
                      t(mut.mat[hm.genes, hm$sampleID]), check.names = FALSE)
anno.col <- c(list(Pseudotime = pseudotime.col, TS = ts.cols, Trajectory = traj.cols),
              setNames(rep(list(col_fun), length(ctps)), ctp.lab[ctps]),
              setNames(rep(list(mut.cols), length(hm.genes)), hm.genes))
ha <- HeatmapAnnotation(df = anno.df, col = anno.col, na_col = "gray65", show_legend = FALSE,
                        annotation_name_gp = gpar(fontsize = 8), simple_anno_size = unit(0.29, "cm"),
                        gap = unit(c(0.6, 0, 0.6, 0, 0, 0, 0, 0.6, rep(0, length(hm.genes) - 1)), "mm"))

# Labeled genes
text.genes <- tibble(gene = c("HAO2", "SLC2A2", "ALDH1L1", "EDN2", "FABP7", "PGF", "ESM1", "AOC1", "HLA-G", "THPO", "SAA1",
                              "FGG", "CP", "PTHLH", "IL6", "CENPA", "CDC20", "AURKB"),
                     CTP  = c(rep("R1", 3), rep("R2", 4), rep("R4", 4), rep("R3", 4), rep("MP-Prolif", 3)))
mark <- df_genes %>% mutate(i = row_number(), CTP = as.character(CTP)) %>% inner_join(text.genes, by = c("gene", "CTP"))
stopifnot(nrow(mark) == nrow(text.genes))
left_mark <- rowAnnotation(mark = anno_mark(at = mark$i, labels = mark$gene, side = "left", labels_gp = gpar(fontsize = 8)))

h <- Heatmap(mat, col = hm.col, top_annotation = ha, left_annotation = left_mark,
             show_heatmap_legend = FALSE, show_column_names = FALSE, show_row_names = FALSE,
             cluster_rows = FALSE, cluster_columns = FALSE, column_split = hm$Trajectory, column_gap = unit(1, "mm"),
             row_split = df_genes$CTP, row_title_side = "right", row_title_rot = 0, height = unit(2.35, "in"),
             row_title_gp = gpar(fontsize = 8), column_title_gp = gpar(fontsize = 8, fontface = "bold"),
             border = "black", use_raster = TRUE, raster_quality = 3)

lg <- function(...) Legend(..., title_gp = gpar(fontsize = 8), labels_gp = gpar(fontsize = 8),
                           grid_width = unit(2.5, "mm"), grid_height = unit(2.5, "mm"))
legs <- packLegend(
  lg(col_fun = pseudotime.col, title = "Pseudotime", direction = "horizontal", legend_width = unit(1.5, "cm")),
  lg(labels = names(ts.cols), legend_gp = gpar(fill = ts.cols), title = "TS", nrow = 1),
  lg(labels = names(traj.cols), legend_gp = gpar(fill = traj.cols), title = "Trajectory", nrow = 1),
  lg(col_fun = col_fun, title = "CTPscore", direction = "horizontal", legend_width = unit(1.5, "cm")),
  lg(labels = c("Alt", "Wt", "NA"), legend_gp = gpar(fill = c("#D7191C", "gray90", "gray65")), title = "Alteration", nrow = 1),
  lg(col_fun = hm.col, title = "Norm. exp.", direction = "horizontal", legend_width = unit(1.5, "cm")),
  direction = "horizontal", column_gap = unit(4, "mm"))

gC <- grid.grabExpr(draw(h, annotation_legend_list = legs, annotation_legend_side = "bottom",
                         padding = unit(c(2, 8, 2, 2), "mm")), width = 7.4, height = 5.0)
saveRDS(gC, here(output.path, "Fig4C_panel.rds"))


# Panel D — TME by TS x trajectory ####
d.df <- ps %>% dplyr::select(sampleID, TS, Trajectory) %>%
  bind_cols(as_tibble(t(CTPscore[tme, ps$sampleID])),
            as_tibble(t(CTPutil[paste0(tme, "_util"), ps$sampleID]) == 1)) %>%
  first_tcga_sample()
d.res <- map_dfr(tme, function(t) {
  x <- d.df %>% transmute(TS, Trajectory, z = .data[[t]], util = .data[[paste0(t, "_util")]])
  m <- summary(glm(util ~ as.numeric(TS) + Trajectory, family = binomial, data = x))$coefficients
  x %>% group_by(Trajectory, TS) %>%
    summarise(n = n(), mean_z = mean(z), pct_util = 100 * mean(util),
              lo = 100 * binom.test(sum(util), n())$conf.int[1], hi = 100 * binom.test(sum(util), n())$conf.int[2], .groups = "drop") %>%
    mutate(feature = t, beta_TS = m[2, 1], p_TS = m[2, 4], beta_traj = m[3, 1], p_traj = m[3, 4])
}) %>% mutate(feature = factor(feature, levels = tme))
write_csv(d.res, here(output.path, "fig4D_TME_by_TS_trajectory.csv"))

d.lab <- d.res %>% distinct(feature, p_TS, p_traj) %>%
  mutate(lab = paste0("Stage p = ", fmt_p(p_TS), "\nTraj. p = ", fmt_p(p_traj)))
pD <- ggplot(d.res, aes(TS, pct_util, color = Trajectory, group = Trajectory)) +
  geom_line(linewidth = 0.4, position = position_dodge(0.25)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), size = 0.15, linewidth = 0.3, position = position_dodge(0.25)) +
  geom_text(data = d.lab, aes(x = 0.6, y = 100, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 1,
            size = 8 / .pt, lineheight = 0.9) +
  scale_color_manual(values = traj.cols, name = NULL) + scale_x_discrete(labels = ts.lab) +
  scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  facet_wrap(~feature, nrow = 1) + labs(x = NULL, y = "% utilizing (95% CI)") +
  th + theme(legend.position = "bottom")
saveRDS(pD, here(output.path, "Fig4D_panel.rds"))

sessionInfo()

#' ---
#' title: Figure S4 — MP-Ychr / sex association across bulk + scRNA-seq cohorts
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Four panels in one script:
#'   A. Bulk forest plot: logistic regression of male sex on each CTP
#'      z-score across the unified bulk cohort (TCGA + IM151 + JR101).
#'   B. Bulk boxplot of MP-Ychr z-score by sex, faceted by dataset.
#'   C. C1 positional ORA of the MP-Ychr marker genes (clusterProfiler).
#'   D. scRNA-seq UMAP grid stratified by Male / Female, showing cell
#'      types and MP-Ychr per-cell z-scores per dataset.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ggpubr)
library(broom)
library(patchwork)
library(ggrastr)

set.seed(123)

here::i_am("code/figS4_MPYchr_sex.R")
output.path <- here("output/figS4/figS4_MPYchr_sex")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)
source(here("code/functions/first_tcga_sample.R"))


# Bulk inputs (Panels A + B) ####
se   <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
zsc  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
util <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))

zsc.df  <- as.data.frame(t(zsc));  zsc.df$sampleID  <- rownames(zsc.df)
util.df <- as.data.frame(t(util)); util.df$sampleID <- rownames(util.df)

meta_full <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
                      show_col_types = FALSE)

plot <- as.data.frame(colData(se)) %>%
  left_join(dplyr::select(meta_full, sampleID, sex), by = "sampleID") %>%
  left_join(zsc.df,  by = "sampleID") %>%
  left_join(util.df, by = "sampleID") %>%
  filter(type != "Normal", !is.na(sex)) %>%
  first_tcga_sample()


# Panel A — forest plot ####
analysis_df <- plot %>% mutate(is_male = ifelse(sex == "Male", 1L, 0L))
ctp_columns <- rownames(zsc)

results <- map_dfr(ctp_columns, function(ctp_name) {
  f <- as.formula(paste0("is_male ~ `", ctp_name, "`"))
  m <- try(glm(f, data = analysis_df, family = binomial), silent = TRUE)
  if (inherits(m, "try-error")) return(NULL)
  tidy(m, conf.int = TRUE) %>%
    filter(term != "(Intercept)") %>%
    mutate(ctp = ctp_name) %>%
    dplyr::select(ctp, estimate, conf.low, conf.high, p.value)
}) %>%
  mutate(p.value = p.adjust(p.value, "BH")) %>%
  arrange(desc(estimate)) %>%
  mutate(ctp          = factor(ctp, levels = ctp),
         significance = ifelse(p.value < 0.05, "Sig", "NS"))

g_forest <- ggplot(results, aes(x = estimate, y = ctp, color = significance)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.2, size = 0.3) +
  geom_point(size = 1) +
  scale_color_manual(values = c("Sig" = "firebrick", "NS" = "grey70")) +
  labs(x = "Logistic regression coefficient", y = NULL, color = "FDR < 0.05") +
  theme_bw(base_size = 8) +
  theme(axis.text.y = element_text(face = "bold"), legend.position = "bottom")


# Panel B — MP-Ychr boxplot by sex × dataset ####
plot$`MP-Ychr_util` <- factor(plot$`MP-Ychr_util`)

g_box <- ggplot(plot, aes(x = sex, y = `MP-Ychr`)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               color = "black", fill = "white") +
  geom_jitter(aes(color = `MP-Ychr_util`), size = 0.4, width = 0.15, alpha = 0.6) +
  scale_color_manual(values = c("1" = "#CB181D", "0" = "grey70"),
                     labels = c("0" = "n.s.", "1" = "sig"), name = "CTPutil") +
  stat_compare_means(method = "wilcox.test", label = "p.signif", label.y.npc = 0.95,
                     size = 2.2, hide.ns = TRUE) +
  facet_wrap(~dataset, scales = "free_y", nrow = 1, strip.position = "top") +
  theme_bw(base_size = 8) +
  theme(panel.grid       = element_blank(),
        axis.title       = element_blank(),
        axis.text.x      = element_text(size = 7, angle = 45, hjust = 1, vjust = 1),
        axis.text.y      = element_text(size = 7),
        strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold"),
        legend.position  = "right")


# Panel D — scRNA-seq sex-stratified UMAP grid for MP-Ychr ####
li.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"))
zhang.meta <- read_rds(here("output/3.03_score_ctps_scrna/Zhang/ctp.meta.rds"))
al.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Alchahin/ctp.meta.rds"))


# Harmonize sex column (sources use "male"/"female" or M/F or absent)
norm_sex <- function(df) {
  if (!"sex" %in% names(df)) df$sex <- NA_character_
  df %>% mutate(sex = case_when(tolower(sex) %in% c("m", "male")   ~ "Male",
                                tolower(sex) %in% c("f", "female") ~ "Female",
                                TRUE ~ NA_character_))
}

# Li: pull sex from patient_meta if not already in cell metadata
pt_meta <- readxl::read_excel(here("data/li2022/patient_meta.xlsx")) %>%
  dplyr::rename(ptID = Patient_ID)

if (!"sex" %in% names(li.meta)) {
  li.meta <- li.meta %>%
    dplyr::rename(ptID = patient) %>%
    left_join(dplyr::select(pt_meta, ptID, any_of(c("sex", "Sex"))), by = "ptID")
}
li.meta    <- norm_sex(li.meta)
zhang.meta <- norm_sex(zhang.meta)
al.meta    <- norm_sex(al.meta)

cell.cols <- c("RCC" = "#6A3D9A", "B-Epi" = "#E69F00",
               "Myeloid/APC" = "#009E73", "T/NK" = "#F0E442",
               "B-cell" = "cyan", "Stromal" = "blue3", "Endothelial" = "red3")

datasets_sex <- list(Li = li.meta, Zhang = zhang.meta, Alchahin = al.meta) %>%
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
    coord_equal() + ggtitle(name) + panel_theme
}

plot_ctp <- function(df, name, ctp = "MP-Ychr", pt = 0.20, alpha = 0.9) {
  z <- df[[ctp]]
  z_pos <- pmax(0, z, na.rm = FALSE)
  z_cap <- 4
  ggplot(df, aes(umap1, umap2)) +
    geom_point_rast(data = df[is.na(z) | z <= 0, ], color = "grey90", size = pt, alpha = 0.6) +
    geom_point_rast(data = df[!is.na(z) & z > 0, ],
                    aes(color = z_pos[!is.na(z) & z > 0]),
                    size = pt, alpha = alpha) +
    scale_color_gradientn(colours = c("gray90", "#FC9272", "#CB181D"),
                          values  = scales::rescale(c(0, 2, z_cap), from = c(0, z_cap)),
                          limits  = c(0, z_cap), oob = scales::squish, name = "z") +
    coord_equal() + ggtitle(name) + panel_theme
}


# Figure S4 — assembled ####
s4.text <- theme(text = element_text(family = "Arial"), legend.text = element_text(size = 8), legend.title = element_text(size = 8))
options(ggrastr.default.dpi = 600)

## A: forest ##
gA <- g_forest +
  scale_color_manual(values = c("Sig" = "firebrick", "NS" = "grey70"),
                     labels = c("Sig" = "Significant", "NS" = "Not significant"), name = "FDR < 0.05") +
  guides(color = guide_legend(ncol = 1, title.position = "top")) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) +
  labs(x = "Log odds ratio\n← Female    Male →") +
  theme(axis.text = element_text(size = 8, color = "black"), axis.text.y = element_text(face = "plain"),
        axis.title = element_text(size = 8), panel.grid.minor = element_blank(), plot.margin = margin(2, 8, 2, 2),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

## B: MP-Ychr by sex ##
gB <- g_box +
  scale_color_manual(values = c("1" = "#CB181D", "0" = "grey70"),
                     labels = c("0" = "Not significant", "1" = "Significant"), name = "CTP utilization") +
  labs(y = "MP-Ychr CTPscore") +
  theme(axis.text.x = element_text(size = 8, angle = 45, hjust = 1, vjust = 1, color = "black"),
        axis.text.y = element_text(size = 8, color = "black"), axis.title.y = element_text(size = 8),
        legend.position = "right", legend.margin = margin(0, 0, 0, 0)) +
  guides(color = guide_legend(ncol = 1, title.position = "top", override.aes = list(size = 1.5, alpha = 1)))
gB$layers[[3]]$aes_params[c("size", "family")] <- list(8 / .pt, "Arial")

## C: C1 positional ORA of the MP-Ychr marker genes (clusterProfiler enricher + dotplot) ##
c1.sets  <- clusterProfiler::read.gmt(here("data/gene_signatures/msigdb_v2025.1.Hs_GMTs/c1.all.v2025.1.Hs.symbols.gmt"))
ychr.ora <- clusterProfiler::enricher(rownames(rC3TP::ctp_weights[["MP-Ychr"]]), TERM2GENE = c1.sets,
                                      universe = unique(rowData(se)$SYMBOL),
                                      minGSSize = 1, maxGSSize = Inf, pvalueCutoff = 1, qvalueCutoff = 1)
write_csv(as_tibble(ychr.ora@result), here(output.path, "FigS4C_C1_ORA_MP-Ychr.csv"))

gC <- enrichplot::dotplot(ychr.ora, x = "FoldEnrichment", showCategory = 8, font.size = 8) +
  aes(fill = -log10(p.adjust)) +
  scale_fill_gradient(low = "grey70", high = "firebrick", name = "-log10 FDR") +
  scale_size(range = c(1, 4)) + labs(x = "Fold enrichment") +
  theme(legend.title = element_text(size = 8), legend.text = element_text(size = 8),
        legend.key.size = unit(3, "mm"), legend.key.height = unit(4, "mm"))

## D: sex-stratified UMAPs (rows = dataset; columns = cell type / MP-Ychr by sex) ##
d_theme <- theme(plot.title = element_blank(), legend.position = "none", plot.margin = unit(rep(0.5, 4), "mm"),
                 panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.3))
d_small <- function(p) { for (l in p$layers) l$aes_params$stroke <- 0; p }
d_cell  <- function(df) d_small(plot_celltype(df, NULL, pt = 0.1)) + d_theme
d_ctp   <- function(df) d_small(plot_ctp(df, NULL, pt = 0.1)) + d_theme
d_txt   <- function(x, rot = 0, size = 8) wrap_elements(full = grid::textGrob(x, rot = rot, gp = grid::gpar(fontsize = size, fontfamily = "Arial")))
d_bar   <- function(x, rot = 0) wrap_elements(full = grid::grobTree(
  grid::textGrob(x, x = if (rot) 0.35 else 0.5, y = if (rot) 0.5 else 0.7, rot = rot, gp = grid::gpar(fontsize = 9, fontfamily = "Arial")),
  if (rot) grid::linesGrob(x = c(0.85, 0.85), y = c(0.02, 0.98)) else grid::linesGrob(x = c(0.02, 0.98), y = c(0.15, 0.15))))
d_lgd   <- function(p, ...) ggpubr::as_ggplot(ggpubr::get_legend(p + theme(legend.position = "right", legend.key.size = unit(3, "mm"), text = element_text(family = "Arial"), ...)))

lgd.cell <- d_lgd(plot_celltype(datasets_sex$Li, NULL) + guides(color = guide_legend(override.aes = list(size = 1.5))),
                  legend.title = element_text(size = 8, face = "bold"), legend.text = element_text(size = 8))
lgd.z    <- d_lgd(plot_ctp(filter(datasets_sex$Li, sex == "Male"), NULL) +
                    guides(color = guide_colorbar(title = "MP-Ychr\nCTPscore", barheight = unit(15, "mm"))),
                  legend.title = element_text(size = 8, face = "bold"), legend.text = element_text(size = 8))

d.panels <- imap(datasets_sex, function(df, nm) {
  df_m <- filter(df, sex == "Male"); df_f <- filter(df, sex == "Female")
  list(if (nrow(df_m)) d_cell(df_m) else plot_spacer(), if (nrow(df_f)) d_cell(df_f) else lgd.cell,
       if (nrow(df_m)) d_ctp(df_m)  else plot_spacer(), if (nrow(df_f)) d_ctp(df_f)  else lgd.z)
})
n.ds   <- length(d.panels)
d.list <- c(list(d_bar("Sex"), d_bar("Dataset", rot = 90)),
            map(c("Male", "Female", "Male", "Female"), d_txt),
            map(paste(names(d.panels), "et al."), d_txt, rot = 90),
            flatten(d.panels))
d.design <- do.call(c, c(list(area(1, 3, 1, 6), area(3, 1, 2 + n.ds, 1)),
                         map(3:6, ~ area(2, .x)), map(seq_len(n.ds), ~ area(2 + .x, 2)),
                         flatten(map(seq_len(n.ds), function(r) map(3:6, ~ area(2 + r, .x))))))
gD <- wrap_plots(d.list, design = d.design, widths = c(0.12, 0.1, 1, 1, 1, 1), heights = c(0.14, 0.1, rep(1, n.ds)))

gD <- gD & s4.text

gS4 <- ((free(gA) | (gB / gC)) + plot_layout(widths = c(1, 2))) / wrap_elements(full = gD) +
  plot_layout(heights = c(4, 4.6)) +
  plot_annotation(tag_levels = list(c("A", "B", "C", "D"))) &
  s4.text & theme(plot.tag = element_text(family = "Arial", size = 10, face = "bold"))

ggsave(here(output.path, "FigureS4.pdf"), gS4, width = 7.2, height = 8.8, device = cairo_pdf, bg = "white")

sessionInfo()

#' ---
#' title: Figure S5 — MP-Ychr / sex association across bulk + scRNA-seq cohorts
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Three panels in one script:
#'   A. Bulk forest plot: logistic regression of male sex on each CTP
#'      z-score across the unified bulk cohort (TCGA + IM151 + JR101).
#'   B. Bulk boxplot of MP-Ychr z-score by sex, faceted by dataset.
#'   C. Y-linked-gene rank in the MP-Ychr aggregate-weight distribution.
#'   D. scRNA-seq UMAP grid stratified by Male / Female, showing cell
#'      types and MP-Ychr per-cell z-scores per dataset.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(ggpubr)
library(broom)
library(ggrepel)
library(biomaRt)
library(patchwork)
library(ggrastr)

here::i_am("code/figS5_MPYchr_sex.R")
output.path <- here("output/figS5_MPYchr_sex")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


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
  filter(type != "Normal", !is.na(sex))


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
  mutate(p.value = p.adjust(p.value)) %>%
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

ggsave(here(output.path, "CTPscore_vs_Sex.pdf"), g_forest,
       width = 2, height = 3, dpi = 450)


# Panel B — MP-Ychr boxplot by sex × dataset ####
plot$`MP-Ychr_util` <- factor(plot$`MP-Ychr_util`)

g_box <- ggplot(plot, aes(x = sex, y = `MP-Ychr`)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               color = "black", fill = "white") +
  geom_jitter(aes(color = `MP-Ychr_util`), size = 0.4, width = 0.15, alpha = 0.6) +
  scale_color_manual(values = c("1" = "#CB181D", "0" = "grey70"),
                     labels = c("0" = "n.s.", "1" = "sig"), name = "CTPutil") +
  stat_compare_means(method = "wilcox.test", label = "p.signif",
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

ggsave(here(output.path, "MP_Ychr_vs_Sex.pdf"), g_box,
       width = 3, height = 2.5, dpi = 450)


# Panel C — MP-Ychr Y-linked gene rank ####
agg <- readRDS(here("output/2.03_define_ctps_marker_genes/ctp_aggweights.rds"))

mart <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
gene_locs <- getBM(attributes = c("hgnc_symbol", "chromosome_name"),
                   filters = "hgnc_symbol",
                   values = unique(agg$gene),
                   mart = mart)

agg2 <- agg %>%
  left_join(gene_locs, by = c("gene" = "hgnc_symbol")) %>%
  filter(chromosome_name %in% c(as.character(1:22), "X", "Y")) %>%
  mutate(is_Y = ifelse(chromosome_name == "Y", "Y-linked", "Other"),
         is_Y = replace_na(is_Y, "Other"))

df_plot <- agg2 %>%
  arrange(desc(`MP-Ychr`)) %>%
  mutate(rank = row_number())

label_df <- df_plot %>% filter(is_Y == "Y-linked") %>% slice_head(n = 10)

g_rank <- ggplot(df_plot %>% arrange(is_Y),
                 aes(x = rank, y = `MP-Ychr`)) +
  geom_point(aes(color = is_Y, size = is_Y, alpha = is_Y)) +
  scale_color_manual(values = c("Other" = "grey90", "Y-linked" = "firebrick")) +
  scale_size_manual(values = c("Other" = 1, "Y-linked" = 2)) +
  scale_alpha_manual(values = c("Other" = 0.5, "Y-linked" = 1)) +
  geom_text_repel(data = label_df, aes(label = gene),
                  size = 3, box.padding = 0.5, max.overlaps = 20, color = "black") +
  scale_x_continuous(breaks = seq(0, nrow(df_plot), by = 5000)) +
  labs(x = "Gene rank", y = "MP-Ychr aggWeight",
       title = "Distribution of Y-Linked Genes in MP-Ychr",
       color = "Location") +
  theme_minimal() +
  theme(panel.grid.minor = element_blank(), legend.position = "top") +
  guides(size = "none", alpha = "none")

ggsave(here(output.path, "CTP_MP-Ychr_location_rank.pdf"), g_rank,
       width = 4, height = 3)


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

build_row <- function(df, ds_name) {
  df_m <- df %>% filter(sex == "Male")
  df_f <- df %>% filter(sex == "Female")
  p1 <- if (nrow(df_m)) plot_celltype(df_m, paste0(ds_name, "\nMale - CellType"))   else plot_spacer()
  p2 <- if (nrow(df_f)) plot_celltype(df_f, paste0(ds_name, "\nFemale - CellType")) else plot_spacer()
  p3 <- if (nrow(df_m)) plot_ctp(df_m,      paste0(ds_name, "\nMale - MP-Ychr"))    else plot_spacer()
  p4 <- if (nrow(df_f)) plot_ctp(df_f,      paste0(ds_name, "\nFemale - MP-Ychr"))  else plot_spacer()
  wrap_plots(p1, p2, p3, p4, nrow = 1)
}

big_plot <- wrap_plots(imap(datasets_sex, ~build_row(.x, .y)), ncol = 1) +
  plot_annotation(title = "Stratification by Sex: MP-Ychr",
                  theme = theme(plot.title = element_text(hjust = 0, face = "bold", size = 16)))

ggsave(here(output.path, "UMAP_Stratified_Sex_MP-Ychr.pdf"),
       plot = big_plot, bg = "white",
       width = 20, height = length(datasets_sex) * 4,
       dpi = 450, device = cairo_pdf)

sessionInfo()

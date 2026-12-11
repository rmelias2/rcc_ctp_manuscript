#' ---
#' title: Figure S3B — scRNA-seq cell-type composition per CTP (stacked bar)
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' For each scRNA-seq dataset, stacked bar plot of major-cell-type
#' composition: full dataset baseline followed by 17 CTP columns. Within
#' each CTP, cells called CTP-significant (BH-adjusted p < 0.05) are
#' partitioned by `consolidated_celltype`. Above each bar: total cell
#' count contributing to that bar.

library(here)
library(tidyverse)
library(scales)

here::i_am("code/figS3B_stackedbar.R")
output.path <- here("output/figS3/figS3B_stackedbar")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
fisher_dir <- here("output/3.04_score_ctps_scrna_celltype_fisher")
li_f    <- read_csv(file.path(fisher_dir, "Li_celltype_CTP_fisher.csv"),       show_col_types = FALSE)
zhang_f <- read_csv(file.path(fisher_dir, "Zhang_celltype_CTP_fisher.csv"),    show_col_types = FALSE)
al_f    <- read_csv(file.path(fisher_dir, "Alchahin_celltype_CTP_fisher.csv"), show_col_types = FALSE)

li.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Li/ctp.meta.rds"))
zhang.meta <- read_rds(here("output/3.03_score_ctps_scrna/Zhang/ctp.meta.rds"))
al.meta    <- read_rds(here("output/3.03_score_ctps_scrna/Alchahin/ctp.meta.rds"))


# Orderings ####
ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6",
               "TME-Stroma", "TME-Endo", "TME-Myelo", "TME-Tcell",
               "B-RenEpi", "B-Epi",
               "MP-Prolif", "MP-Cilia", "MP-Unch", "MP-Trans", "MP-Ychr")
cell.order <- c("RCC", "B-Epi", "Myeloid/APC", "T/NK", "B-cell", "Stromal", "Endothelial")
cell.cols  <- c("RCC" = "#6A3D9A", "B-Epi" = "#E69F00",
                "Myeloid/APC" = "#009E73", "T/NK" = "#F0E442",
                "B-cell" = "cyan", "Stromal" = "blue3", "Endothelial" = "red3")


# Per-CTP cell-type counts among "significant" cells (Fisher CSV column `a`) ####
calc_sig_mix <- function(df, dataset) {
  df %>%
    filter(cell_type %in% cell.order) %>%
    group_by(CTP, cell_type) %>%
    summarise(a = sum(a), .groups = "drop") %>%
    group_by(CTP) %>%
    mutate(N_sig = sum(a), pct = a / N_sig, dataset = dataset) %>%
    ungroup()
}

sig_all <- bind_rows(
  calc_sig_mix(li_f,    "Li"),
  calc_sig_mix(zhang_f, "Zhang"),
  calc_sig_mix(al_f,    "Alchahin")
)


# Full-dataset baseline (count of cells by consolidated_celltype) ####
calc_full_mix <- function(meta, dataset) {
  meta %>%
    mutate(consolidated_celltype = if_else(is.na(consolidated_celltype),
                                           "Unk", consolidated_celltype)) %>%
    filter(consolidated_celltype != "Unk") %>%
    dplyr::count(consolidated_celltype) %>%
    rename(cell_type = consolidated_celltype, a = n) %>%
    mutate(N_total = sum(a), pct = a / N_total,
           dataset = dataset, CTP = "Full Dataset")
}

full_all <- bind_rows(
  calc_full_mix(li.meta,    "Li"),
  calc_full_mix(zhang.meta, "Zhang"),
  calc_full_mix(al.meta,    "Alchahin")
)


# Combine + plot ####
plot_df <- bind_rows(full_all, sig_all) %>%
  filter(cell_type %in% cell.order) %>%
  mutate(CTP       = factor(CTP, levels = c("Full Dataset", ctp.order)),
         cell_type = factor(cell_type, levels = cell.order),
         dataset   = factor(dataset, levels = c("Li", "Zhang", "Alchahin")))

pal <- cell.cols[intersect(names(cell.cols), levels(plot_df$cell_type))]

totals_label <- plot_df %>%
  group_by(dataset, CTP) %>%
  summarise(N_total = sum(a, na.rm = TRUE), .groups = "drop")

# Figure S3B version — 8 pt text, saved for assembly in figS3_UMAPs_binned.R ####
gS3B <- ggplot(plot_df, aes(x = CTP, y = pct, fill = cell_type)) +
  geom_col(width = 0.9, color = "grey25", linewidth = 0.2) +
  geom_text(data = totals_label, aes(x = CTP, y = 1.02, label = scales::comma(N_total)),
            inherit.aes = FALSE, size = 8 / .pt, angle = 45, hjust = 0) +
  scale_y_continuous(labels = percent_format(accuracy = 1), limits = c(0, 1.35),
                     breaks = c(0, 0.5, 1)) +
  scale_fill_manual(values = pal, drop = FALSE, labels = c("B-Epi" = "Benign-Epi")) +
  labs(x = NULL, y = NULL, fill = "Cell type") +
  facet_wrap(~ dataset, ncol = 1, strip.position = "left") +
  theme_minimal(base_size = 8) +
  theme(panel.grid         = element_blank(),
        axis.text          = element_text(size = 8),
        axis.text.x        = element_text(angle = 45, hjust = 1),
        strip.placement    = "outside",
        strip.text         = element_text(size = 8, face = "bold"),
        legend.title       = element_text(size = 8, face = "bold"),
        legend.text        = element_text(size = 8),
        legend.key.size    = unit(3, "mm"))

saveRDS(gS3B, here(output.path, "FigS3B_panel.rds"))

sessionInfo()

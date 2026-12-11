#' ---
#' title: Figure S6 — Validation dotplot, BAP1/PBRM1 subclusters, R5/R6 by histology
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: CTP × mutation logistic-regression dotplot in CheckMate + TRACERx
#'          (results from 3.07_associate_ctps_mutations).
#' Panel B: % utilizing R1-R6 / MP-Prolif by BAP1 / PBRM1 / DM / WT group (VHL-called samples,
#'          as in Fig 3C); Fisher's exact BAP1 vs PBRM1 and WT vs others, BH-adjusted.
#' Panel C: % utilizing per Fig 3C subcluster (PBRM1, WT).
#' Panel D: alteration frequency across WT subclusters; Fisher's exact R5/R6 vs other WT, BH-adjusted.
#' Panel E: R5/R6 in ccRCC vs nccRCC tumors and tumorgrafts (3.02 scores, 1.07 histology);
#'          Fisher's exact test on utilization.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(scales)
library(ggpubr)
library(patchwork)

here::i_am("code/figS6_validation_dotplot.R")
source(here("code/functions/first_tcga_sample.R"))
output.path <- here("output/figS6/figS6_validation_dotplot")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

pt_to_mm <- 8 / .pt


# Panel A — CTP × mutation validation dotplot ####
cm_assoc <- read_csv(here("output/3.07_associate_ctps_mutations/checkmate_associations.csv"),
                     show_col_types = FALSE)
tx_assoc <- read_csv(here("output/3.07_associate_ctps_mutations/tracerx_associations.csv"),
                     show_col_types = FALSE)

pattern_order <- c("R1", "R2", "R3", "R4", "R5", "R6",
                   "TME-Endo", "TME-Myelo", "TME-Stroma", "TME-Tcell",
                   "B-Epi", "B-RenEpi",
                   "MP-Prolif", "MP-Trans", "MP-Cilia", "MP-Ychr", "MP-Unch")
gene_order    <- c("VHL", "PBRM1", "KDM5C", "TSC1", "PTEN", "BAP1",
                   "TP53", "CDKN2A")
dataset_order <- c("CheckMate", "TRACERx")

dot.df <- bind_rows(cm_assoc, tx_assoc) %>%
  mutate(pattern = str_replace(CTP, "_", "-"),
         fdr.bin = case_when(adj.p <= 0.01 ~ "0.01",
                             adj.p <= 0.05 ~ "0.05",
                             adj.p <= 0.10 ~ "0.1",
                             TRUE          ~ "n.s")) %>%
  filter(pattern %in% pattern_order, gene %in% gene_order,
         cohort %in% dataset_order) %>%
  mutate(pattern = factor(pattern, levels = rev(pattern_order)),
         gene    = factor(gene, levels = gene_order),
         cohort  = factor(cohort, levels = dataset_order))

p_A <- ggplot(dot.df, aes(x = cohort, y = pattern)) +
  geom_point(aes(size = fdr.bin, color = estimate)) +
  scale_size_manual(name = "FDR",
                    values = c("n.s" = 0.5, "0.1" = 1, "0.05" = 1.5, "0.01" = 2),
                    labels = c("≤0.01", "≤0.05", "≤0.1", "n.s"),
                    guide  = guide_legend(keywidth  = unit(0.3, "cm"),
                                          keyheight = unit(0.3, "cm"),
                                          title.theme = element_text(size = 8),
                                          label.theme = element_text(size = 8))) +
  scale_color_gradient2(name = "Coef",
                        low = "blue", mid = "white", high = "red",
                        midpoint = 0, limits = c(-0.5, 0.5), oob = squish,
                        guide = guide_colorbar(barwidth  = unit(0.3, "cm"),
                                               barheight = unit(2, "cm"),
                                               title.theme = element_text(size = 8),
                                               label.theme = element_text(size = 8))) +
  facet_wrap(~gene, nrow = 1, scales = "free_x", strip.position = "top") +
  scale_x_discrete(position = "bottom") +
  theme_classic(base_size = 8) +
  theme(axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                        size = 8, color = "black"),
        axis.ticks.x     = element_blank(),
        strip.placement  = "outside",
        strip.background = element_blank(),
        panel.border     = element_rect(color = "black", fill = NA),
        strip.text.x     = element_text(size = 8, face = "bold"),
        strip.clip       = "off",
        axis.text.y      = element_text(size = 8, color = "black"),
        axis.title       = element_blank(),
        panel.spacing.x  = unit(0.1, "cm"),
        panel.grid       = element_blank(),
        plot.margin      = margin(2, 2, 2, 2)) +
  labs(y = NULL)


# Shared inputs for panels B-D ####
util  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
mut   <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
subcl <- read_csv(here("output/3.11_define_bap1_pbrm1_subclusters/subclusters.csv"), show_col_types = FALSE)
rownames(util) <- sub("_util$", "", rownames(util))

# Fig 3C cohort: VHL non-NA, BAP1/PBRM1/DM/WT groups
mut.matrix <- mut[, !is.na(mut["VHL", ])]
mut.matrix <- mut.matrix[, first_tcga_sample(tibble(sampleID = colnames(mut.matrix)))$sampleID]
mut.df <- as.data.frame(t(mut.matrix)) %>%
  rownames_to_column("sampleID") %>%
  mutate(BAP1_PBRM1 = case_when(BAP1 == "Alt" & PBRM1 == "Alt" ~ "DM",
                                BAP1 == "Alt"                  ~ "BAP1",
                                PBRM1 == "Alt"                 ~ "PBRM1",
                                TRUE                           ~ "WT"),
         BAP1_PBRM1 = factor(BAP1_PBRM1, levels = c("BAP1", "PBRM1", "DM", "WT"))) %>%
  filter(sampleID %in% colnames(util))
print(count(mut.df, BAP1_PBRM1))

ctp.order   <- c("R1", "R2", "R3", "R4", "R5", "R6", "MP-Prolif")
col.order   <- c(ctp.order, "Any R1-R4")
subcl.order <- c("PBRM1: R1/R2", "PBRM1: R3/MP-Prolif",
                 "WT: R1-R4", "WT: R5/R6", "WT: MP-Prolif only", "WT: Other")
subcl <- subcl %>%
  mutate(key   = factor(paste0(BAP1_PBRM1, ": ", subcluster), levels = subcl.order),
         group = factor(BAP1_PBRM1, levels = c("PBRM1", "WT")))
subcl.cols <- deframe(distinct(subcl, key, color))

util_long <- function(ids) {
  as.data.frame(t(util[ctp.order, ids])) %>%
    mutate(`Any R1-R4` = as.integer(R1 + R2 + R3 + R4 > 0), sampleID = ids) %>%
    pivot_longer(-sampleID, names_to = "CTP", values_to = "util")
}
p_sym <- function(p) as.character(symnum(p, corr = FALSE, na = FALSE, cutpoints = c(0, 1e-3, 0.01, 0.05, 1),
                                         symbols = c("***", "**", "*", "ns")))

tile_theme <- theme_classic(base_size = 8) +
  theme(axis.text.x       = element_text(size = 8, color = "black", angle = 45, hjust = 0, vjust = 0),
        axis.text.y       = element_text(size = 8, color = "black"),
        axis.ticks        = element_blank(),
        axis.line         = element_blank(),
        strip.placement   = "outside",
        strip.background  = element_blank(),
        strip.text.y.left = element_text(size = 8, face = "bold", angle = 90),
        strip.text.x      = element_blank(),
        legend.title      = element_text(size = 8, vjust = 0.8),
        legend.text       = element_text(size = 8),
        legend.position   = "bottom",
        panel.spacing     = unit(0.15, "cm"),
        plot.margin       = margin(2, 2, 2, 2))
pct_fill <- function(name) {
  scale_fill_gradient(name = name, low = "white", high = "#B2182B", limits = c(0, 100), na.value = NA,
                      guide = guide_colorbar(barwidth = unit(2, "cm"), barheight = unit(0.25, "cm")))
}


# Panel B — % utilizing by BAP1/PBRM1 genotype group ####
long.B <- util_long(mut.df$sampleID) %>%
  left_join(mut.df %>% dplyr::select(sampleID, BAP1_PBRM1), by = "sampleID")

tab.B <- long.B %>%
  group_by(BAP1_PBRM1, CTP) %>%
  summarise(n = dplyr::n(), n_util = sum(util), pct = 100 * n_util / n, .groups = "drop")

test.B <- bind_rows(
  long.B %>% filter(BAP1_PBRM1 %in% c("BAP1", "PBRM1")) %>% droplevels() %>%
    group_by(CTP) %>% summarise(p = fisher.test(table(BAP1_PBRM1, util))$p.value, .groups = "drop") %>%
    mutate(test = "BAP1 vs PBRM1"),
  long.B %>% group_by(CTP) %>%
    summarise(p = fisher.test(table(BAP1_PBRM1 == "WT", util))$p.value, .groups = "drop") %>%
    mutate(test = "WT vs others")) %>%
  mutate(adj.p = p.adjust(p, method = "BH"), label = p_sym(adj.p))

write_csv(tab.B, here(output.path, "figS6B_utilization_by_group.csv"))
write_csv(test.B, here(output.path, "figS6B_fisher.csv"))

plot.B <- bind_rows(tab.B %>% mutate(row = as.character(paste0(BAP1_PBRM1, " (n=", n, ")")), block = "pct"),
                    test.B %>% mutate(row = test, block = "test")) %>%
  mutate(CTP   = factor(CTP, levels = col.order),
         row   = factor(row, levels = rev(unique(row))),
         block = factor(block, levels = c("pct", "test")),
         side  = factor(if_else(CTP == "Any R1-R4", "any", "ctp"), levels = c("ctp", "any")),
         text  = if_else(block == "pct", as.character(round(pct)), label))

p_B <- ggplot(plot.B, aes(x = CTP, y = row)) +
  geom_tile(aes(fill = if_else(block == "pct", pct, NA_real_)), color = "white", linewidth = 0.4) +
  geom_text(aes(label = text, color = block == "pct" & pct > 60), size = pt_to_mm) +
  facet_grid(block ~ side, scales = "free", space = "free") +
  pct_fill("% utilizing") +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  tile_theme +
  theme(strip.text.y = element_blank())


# Panel C — % utilizing per Fig 3C subcluster (PBRM1 and WT) ####
tab.C <- util_long(subcl$sampleID) %>%
  left_join(subcl %>% dplyr::select(sampleID, group, key), by = "sampleID") %>%
  group_by(group, key, CTP) %>%
  summarise(n = dplyr::n(), n_util = sum(util), pct = 100 * n_util / n, .groups = "drop") %>%
  mutate(CTP  = factor(CTP, levels = col.order),
         side = factor(if_else(CTP == "Any R1-R4", "any", "ctp"), levels = c("ctp", "any")))

write_csv(tab.C, here(output.path, "figS6C_subcluster_utilization.csv"))

n.C <- distinct(tab.C, group, key, n)
key_lab <- function(k) paste0(sub("^.*: ", "", k), " (n=", n.C$n[match(k, n.C$key)], ")")

p_Cstrip <- ggplot(n.C, aes(x = 1, y = fct_rev(key), fill = key)) +
  geom_tile(color = "white", linewidth = 0.4) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_fill_manual(values = subcl.cols, guide = "none") +
  scale_y_discrete(labels = key_lab) +
  scale_x_continuous(position = "top", breaks = 1, labels = " ") +
  labs(x = NULL, y = NULL) +
  tile_theme +
  theme(plot.margin = margin(2, 0, 2, 2))

p_C <- ggplot(tab.C, aes(x = CTP, y = fct_rev(key), fill = pct)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(aes(label = round(pct), color = pct > 60), size = pt_to_mm) +
  facet_grid(group ~ side, scales = "free", space = "free") +
  pct_fill("% utilizing") +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  tile_theme +
  theme(axis.text.y = element_blank(), strip.text.y = element_blank(), legend.position = "none",
        plot.margin = margin(2, 2, 2, 0))


# Panel D — alteration frequency across WT subclusters ####
alt.genes <- c("VHL" = "VHL", "TFE3_TFEB_fusion" = "TFE3/B fusion", "NF2" = "NF2", "CDKN2A" = "CDKN2A mut/del")
wt <- subcl %>% filter(BAP1_PBRM1 == "WT") %>% droplevels()

long.D <- map_dfr(names(alt.genes), ~ tibble(sampleID = wt$sampleID, key = wt$key, gene = .x,
                                             alt = mut.matrix[.x, wt$sampleID])) %>%
  filter(!is.na(alt))

tab.D <- long.D %>%
  group_by(key, gene) %>%
  summarise(n = dplyr::n(), n_alt = sum(alt == "Alt"), pct = 100 * n_alt / n, .groups = "drop")
test.D <- long.D %>%
  group_by(gene) %>%
  summarise(p = fisher.test(table(key == "WT: R5/R6", alt == "Alt"))$p.value, .groups = "drop") %>%
  mutate(adj.p = p.adjust(p, method = "BH"), label = p_sym(adj.p))

write_csv(tab.D, here(output.path, "figS6D_WT_subcluster_alterations.csv"))
write_csv(test.D, here(output.path, "figS6D_fisher.csv"))

plot.D <- bind_rows(tab.D %>% mutate(row = as.character(key), block = "pct"),
                    test.D %>% mutate(row = "R5/R6 vs other WT", block = "test")) %>%
  mutate(gene  = factor(alt.genes[gene], levels = alt.genes),
         row   = factor(row, levels = rev(c(levels(wt$key), "R5/R6 vs other WT"))),
         block = factor(block, levels = c("pct", "test")),
         text  = if_else(block == "pct", as.character(round(pct)), label))

p_D <- ggplot(plot.D, aes(x = gene, y = row)) +
  geom_tile(aes(fill = if_else(block == "pct", pct, NA_real_)), color = "white", linewidth = 0.4) +
  geom_text(aes(label = text, color = block == "pct" & pct > 60), size = pt_to_mm) +
  facet_grid(block ~ ., scales = "free", space = "free") +
  pct_fill("% altered") +
  scale_color_manual(values = c("FALSE" = "black", "TRUE" = "white"), guide = "none") +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  tile_theme +
  theme(axis.text.y = element_blank(), strip.text.y = element_blank(), plot.margin = margin(2, 2, 2, 0))

d.strip <- distinct(plot.D, row, block) %>% mutate(key = if_else(block == "pct", as.character(row), NA_character_))
p_Dstrip <- ggplot(d.strip, aes(x = 1, y = row, fill = key)) +
  geom_tile(color = "white", linewidth = 0.4) +
  facet_grid(block ~ ., scales = "free_y", space = "free_y", switch = "y",
             labeller = as_labeller(c(pct = "BAP1/PBRM1 WT tumors", test = " "))) +
  scale_fill_manual(values = subcl.cols, na.value = NA, guide = "none") +
  scale_y_discrete(labels = function(k) if_else(k %in% levels(wt$key), key_lab(k), k)) +
  scale_x_continuous(position = "top", breaks = 1, labels = "Cluster") +
  labs(x = NULL, y = NULL) +
  tile_theme +
  theme(plot.margin = margin(2, 0, 2, 2), axis.text.x = element_text(size = 8, face = "bold", angle = 0, hjust = 1, vjust = 0))


# Panel E — R5/R6 in ccRCC vs nccRCC tumors and tumorgrafts ####
pdx.z    <- readRDS(here("output/3.02_score_ctps_pdx/pdx_zscores.rds"))
pdx.util <- readRDS(here("output/3.02_score_ctps_pdx/pdx_util.rds"))
rownames(pdx.util) <- sub("_util$", "", rownames(pdx.util))
pdx.meta <- readRDS(here("output/1.07_dataprep_pdx_utsw_tg/tg_meta.rds")) %>%
  filter(sample_label %in% colnames(pdx.z), group %in% c("Tumor", "Tumorgraft"))
print(count(pdx.meta, group, subtype))

r56.df <- as.data.frame(t(pdx.z[c("R5", "R6"), pdx.meta$sample_label])) %>%
  mutate(sample = pdx.meta$sample_label, group = pdx.meta$group, subtype = pdx.meta$subtype) %>%
  pivot_longer(c(R5, R6), names_to = "CTP", values_to = "z") %>%
  mutate(on = pdx.util[cbind(CTP, sample)] == 1)

r56.test <- r56.df %>%
  group_by(CTP, group) %>%
  summarise(n_cc = sum(subtype == "ccRCC"), on_cc = sum(on & subtype == "ccRCC"),
            n_ncc = sum(subtype == "nccRCC"), on_ncc = sum(on & subtype == "nccRCC"),
            p = fisher.test(table(subtype, factor(on, levels = c(TRUE, FALSE))))$p.value,
            y.position = max(z) + 0.08 * (max(z) - min(z)),
            .groups = "drop") %>%
  mutate(label = as.character(symnum(p, corr = FALSE, na = FALSE, cutpoints = c(0, 1e-4, 1e-3, 0.01, 0.05, 1),
                                     symbols = c("****", "***", "**", "*", "ns"))))
write_csv(r56.test, here(output.path, "figS6E_R5R6_ccRCC_vs_nccRCC_fisher.csv"))

p_E <- ggplot(r56.df, aes(x = subtype, y = z)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, linewidth = 0.3,
               color = "black", fill = "white") +
  geom_point(aes(color = on), size = 0.4, alpha = 0.6,
             position = position_jitter(width = 0.15, seed = 1)) +
  scale_color_manual(values = c("TRUE" = "#CB181D", "FALSE" = "grey70"),
                     labels = c("FALSE" = "n.s.", "TRUE" = "sig"),
                     name   = "CTP utilization",
                     guide  = guide_legend(override.aes = list(size = 2, alpha = 1))) +
  geom_bracket(data = r56.test, aes(xmin = "ccRCC", xmax = "nccRCC", y.position = y.position, label = label),
               inherit.aes = FALSE, label.size = 8 / .pt, tip.length = 0.02, size = 0.25, vjust = 0.3) +
  facet_grid(CTP ~ group, scales = "free_y") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.16))) +
  labs(x = NULL, y = "CTPscore") +
  theme_bw(base_size = 8) +
  theme(panel.grid       = element_blank(),
        axis.title       = element_text(size = 8),
        axis.text        = element_text(size = 8, color = "black"),
        strip.background = element_blank(),
        strip.text       = element_text(size = 8, face = "bold"),
        legend.position  = "bottom",
        legend.key.size  = unit(0.25, "cm"),
        legend.text      = element_text(size = 8),
        legend.title     = element_text(size = 8),
        legend.margin    = margin(0, 0, 0, 0),
        plot.margin      = margin(1, 1, 1, 1, "mm"))


# Assemble ####
tag_theme <- theme(plot.tag = element_text(size = 10, face = "bold"))
row2 <- (p_B + labs(tag = "B") + tag_theme) + plot_spacer() +
  (p_Cstrip + labs(tag = "C") + tag_theme) + p_C +
  plot_layout(widths = c(8, 0.6, 0.25, 8))
row3 <- (p_Dstrip + labs(tag = "D") + tag_theme) + p_D + plot_spacer() + (p_E + labs(tag = "E") + tag_theme) +
  plot_layout(widths = c(0.25, 3, 1, 4))
p_S7 <- (p_A + labs(tag = "A") + tag_theme) / row2 / row3 +
  plot_layout(heights = c(3.1, 2.1, 2.6))

ggsave(here(output.path, "FigureS6.pdf"), p_S7, width = 7.2, height = 9.4,
       device = cairo_pdf, family = "Arial")


sessionInfo()

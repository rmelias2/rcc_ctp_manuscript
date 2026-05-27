#' ---
#' title: Figure S7 — Validation dotplot + BAP1/PBRM1 utilization panels
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: CTP × mutation logistic-regression dotplot in CheckMate + TRACERx
#'          (same logic as Fig 3A; results from 3.07_associate_ctps_mutations).
#' Panel B: Per-CTP utilization fraction by BAP1 / PBRM1 / DM / WT group
#'          (discovery cohort, VHL-called samples — same restriction as Fig 3B/C).
#'          Faceted by CTP with all-pairwise Fisher's exact brackets
#'          (BH-adjusted across 42 pairs); only significant pairs drawn.
#' Panel C: Fraction utilizing ANY of R1-R4 by BAP1 / PBRM1 / DM / WT group
#'          (same cohort as Panel B).

library(here)
library(tidyverse)
library(scales)
library(ggsignif)

here::i_am("code/figS7_validation_dotplot.R")
output.path <- here("output/figS7_validation_dotplot")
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
  mutate(pattern = factor(pattern, levels = pattern_order),
         gene    = factor(gene, levels = rev(gene_order)),
         cohort  = factor(cohort, levels = dataset_order))

p_A <- ggplot(dot.df, aes(x = cohort, y = gene)) +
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
  facet_wrap(~pattern, nrow = 1, scales = "free_x", strip.position = "top") +
  scale_x_discrete(position = "bottom") +
  theme_classic(base_size = 8) +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1, vjust = 1,
                                        size = 8, color = "black"),
        axis.ticks.x     = element_blank(),
        strip.placement  = "outside",
        strip.background = element_blank(),
        panel.border     = element_rect(color = "black", fill = NA),
        strip.text.x     = element_text(angle = -45, hjust = 1.2, vjust = 1,
                                        size = 8, face = "bold"),
        axis.text.y      = element_text(size = 8, color = "black"),
        axis.title       = element_blank(),
        panel.spacing.x  = unit(0.1, "cm"),
        panel.grid       = element_blank(),
        plot.margin      = margin(2, 2, 2, 2)) +
  labs(y = NULL)

ggsave(here(output.path, "figS7A_CTP_mutation_dotplot.pdf"),
       plot = p_A, width = 6, height = 2.5,
       device = cairo_pdf, fallback_resolution = 300)


# Shared inputs for panels B + C ####
util <- readRDS(here("output/3.01_score_ctps_bulk/CTP_util.rds"))
mut  <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
rownames(util) <- sub("_util$", "", rownames(util))

# Fig 3C cohort: VHL non-NA, BAP1/PBRM1/DM/WT groups
mut.matrix <- mut[, !is.na(mut["VHL", ])]

mut.df <- as.data.frame(t(mut.matrix)) %>%
  rownames_to_column("sampleID") %>%
  mutate(BAP1_PBRM1 = case_when(BAP1 == "Alt" & PBRM1 == "Alt" ~ "DM",
                                BAP1 == "Alt"                  ~ "BAP1",
                                PBRM1 == "Alt"                 ~ "PBRM1",
                                TRUE                           ~ "WT"),
         BAP1_PBRM1 = factor(BAP1_PBRM1, levels = c("BAP1", "PBRM1", "DM", "WT")))

samples  <- intersect(mut.df$sampleID, colnames(util))
mut.df   <- mut.df %>% filter(sampleID %in% samples)
util.mat <- util[, mut.df$sampleID]

ctp.order <- c("R1", "R2", "R3", "R4", "R5", "R6", "MP-Prolif")
util.mat  <- util.mat[ctp.order, ]

group.cols <- c("BAP1" = "#E41A1C", "PBRM1" = "#377EB8",
                "DM"   = "#984EA3", "WT"    = "gray50")


# Panel B — per-CTP utilization fraction by BAP1/PBRM1 group ####
util.long <- as.data.frame(t(util.mat)) %>%
  rownames_to_column("sampleID") %>%
  pivot_longer(-sampleID, names_to = "CTP", values_to = "util") %>%
  left_join(mut.df %>% dplyr::select(sampleID, BAP1_PBRM1), by = "sampleID")

frac.df <- util.long %>%
  group_by(BAP1_PBRM1, CTP) %>%
  summarise(n_total = dplyr::n(),
            n_util  = sum(util, na.rm = TRUE),
            frac    = n_util / n_total,
            .groups = "drop") %>%
  mutate(CTP = factor(CTP, levels = ctp.order))

write_tsv(frac.df, here(output.path, "figS7B_CTPutil_fraction_by_group.tsv"))

groups4    <- c("BAP1", "PBRM1", "DM", "WT")
pair.specs <- combn(groups4, 2, simplify = FALSE)

pair.df <- expand_grid(CTP = ctp.order,
                       pair = seq_along(pair.specs)) %>%
  mutate(g1 = map_chr(pair, ~ pair.specs[[.x]][1]),
         g2 = map_chr(pair, ~ pair.specs[[.x]][2])) %>%
  rowwise() %>%
  mutate(
    n1 = frac.df$n_total[frac.df$CTP == CTP & frac.df$BAP1_PBRM1 == g1],
    x1 = frac.df$n_util [frac.df$CTP == CTP & frac.df$BAP1_PBRM1 == g1],
    n2 = frac.df$n_total[frac.df$CTP == CTP & frac.df$BAP1_PBRM1 == g2],
    x2 = frac.df$n_util [frac.df$CTP == CTP & frac.df$BAP1_PBRM1 == g2],
    p  = fisher.test(matrix(c(x1, n1 - x1, x2, n2 - x2), nrow = 2))$p.value) %>%
  ungroup() %>%
  mutate(adj.p  = p.adjust(p, method = "BH"),
         signif = case_when(adj.p <= 0.001 ~ "***",
                            adj.p <= 0.01  ~ "**",
                            adj.p <= 0.05  ~ "*",
                            TRUE           ~ "ns"),
         CTP    = factor(CTP, levels = ctp.order),
         span   = abs(match(g2, groups4) - match(g1, groups4)))

write_tsv(pair.df %>% dplyr::select(CTP, g1, g2, x1, n1, x2, n2, p, adj.p, signif),
          here(output.path, "figS7B_pairwise_fisher_perCTP.tsv"))

sig.df <- pair.df %>%
  filter(adj.p <= 0.05) %>%
  arrange(CTP, span, match(g1, groups4)) %>%
  group_by(CTP) %>%
  mutate(stack = row_number(),
         y_position = 0.65 + (stack - 1) * 0.035) %>%
  ungroup()

y_top <- max(0.95, max(sig.df$y_position, na.rm = TRUE) + 0.08)

p_B <- ggplot(frac.df, aes(x = BAP1_PBRM1, y = frac, fill = BAP1_PBRM1)) +
  geom_col(color = "black", linewidth = 0.2) +
  geom_text(aes(label = paste0(round(frac * 100), "%")),
            vjust = -0.3, size = pt_to_mm) +
  geom_signif(data = sig.df,
              inherit.aes = FALSE,
              aes(xmin = g1, xmax = g2,
                  annotations = signif, y_position = y_position),
              manual      = TRUE,
              tip_length  = 0.003,
              textsize    = pt_to_mm * 0.9,
              vjust       = 0.5,
              size        = 0.25) +
  facet_wrap(~CTP, nrow = 1) +
  scale_fill_manual(values = group.cols, guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, y_top),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Fraction utilizing CTP") +
  theme_classic(base_size = 8) +
  theme(axis.text.x      = element_text(angle = 45, hjust = 1,
                                         size = 8, color = "black"),
        axis.text.y      = element_text(size = 8, color = "black"),
        axis.title       = element_text(size = 8),
        strip.text       = element_text(face = "bold", size = 8),
        strip.background = element_blank(),
        panel.grid       = element_blank(),
        plot.margin      = margin(2, 2, 2, 2),
        text             = element_text(family = "sans", size = 8))

ggsave(here(output.path, "figS7B_CTPutil_fraction_by_BAP1_PBRM1_group.pdf"),
       p_B, width = 6.5, height = 2.8)


# Panel C — fraction utilizing ANY of R1-R4 by group ####
r1r4.any <- as.data.frame(t(util.mat[c("R1", "R2", "R3", "R4"), ])) %>%
  rownames_to_column("sampleID") %>%
  mutate(any_R1R4 = if_else(rowSums(across(R1:R4), na.rm = TRUE) > 0,
                            1L, 0L)) %>%
  left_join(mut.df %>% dplyr::select(sampleID, BAP1_PBRM1), by = "sampleID")

any.summary <- r1r4.any %>%
  group_by(BAP1_PBRM1) %>%
  summarise(n_total = dplyr::n(),
            n_any   = sum(any_R1R4),
            frac    = n_any / n_total,
            .groups = "drop") %>%
  mutate(label = paste0(BAP1_PBRM1, "\n(n=", n_total, ")"),
         label = factor(label, levels = label))

write_tsv(any.summary, here(output.path, "figS7C_Fraction_anyR1R4_by_group.tsv"))

p_C <- ggplot(any.summary, aes(x = label, y = frac, fill = BAP1_PBRM1)) +
  geom_col(color = "black", linewidth = 0.2, width = 0.7) +
  geom_text(aes(label = paste0(round(frac * 100), "%\n", n_any, "/", n_total)),
            vjust = -0.2, size = pt_to_mm, lineheight = 0.9) +
  scale_fill_manual(values = group.cols, guide = "none") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1.1),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = NULL, y = "Fraction utilizing any of R1-R4") +
  theme_classic(base_size = 8) +
  theme(axis.text.x      = element_text(size = 8, color = "black"),
        axis.text.y      = element_text(size = 8, color = "black"),
        axis.title       = element_text(size = 8),
        panel.grid       = element_blank(),
        plot.margin      = margin(2, 2, 2, 2),
        text             = element_text(family = "sans", size = 8))

ggsave(here(output.path, "figS7C_Fraction_anyR1R4_by_BAP1_PBRM1_group.pdf"),
       p_C, width = 2.6, height = 2.2)

print(any.summary)


sessionInfo()

#' ---
#' title: Figure S8 — trajectory supplementary panels
#' author: Roy Elias
#' date: 2026-10-22
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Panel A: DC1-DC3 projection (same camera as Fig 4A) colored by R1, R2,
#'          R4, R3, MP-Prolif CTPscores.
#' Panel B: same projection colored by pseudotime (R1 root, 3.08).
#' Panel C: same projection colored by dataset.
#' Panel D: pairwise co-utilization log2(OR), Fisher (figS8B_co_occurrence_heatmap.R).
#' Panel E: pseudotime by Fuhrman grade (TCGA), Wilcoxon between adjacent grades.
#' Panel F: TME CTPscores by maximal CTP x trajectory; Spearman trend per
#'          trajectory, Wilcoxon between trajectories per group.
#' Panels are assembled in figS8.R.

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(scales)
library(ggpubr)

set.seed(123)

here::i_am("code/figS8_trajectory_panels.R")
output.path <- here("output/figS8/figS8_trajectory_panels")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)

source(here("code/functions/project_view.R"))
source(here("code/functions/first_tcga_sample.R"))


# Inputs ####
se         <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
pseudotime <- read_csv(here("output/3.08_compute_ctp_pseudotime/pseudotime.csv"), show_col_types = FALSE)
CTPscore   <- read_rds(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
calls      <- read_rds(here("output/3.01_score_ctps_bulk/CTP_calls.rds"))
tcga.meta  <- read_tsv(here("output/1.01_dataprep_bulk_TCGA/TCGA.meta.tsv"), show_col_types = FALSE)
pairs      <- read_csv(here("output/figS8/figS8B_co_occurrence_heatmap/pairwise_fisher_results.csv"), show_col_types = FALSE)

traj.cols <- c("BAP1-like" = "blue", "PBRM1-like" = "brown")
ds.cols   <- c(IM151 = "red", JR101 = "blue", TCGA = "darkgreen")
tme       <- c("TME-Endo", "TME-Tcell", "TME-Myelo", "TME-Stroma")
ctps      <- c("R1", "R2", "R4", "R3", "MP_Prolif")
ctp.lab   <- c(R1 = "R1", R2 = "R2", R4 = "R4", R3 = "R3", MP_Prolif = "MP-Prolif")

ps <- pseudotime %>%
  left_join(dplyr::select(calls, sampleID, Trajectory), by = "sampleID") %>%
  left_join(dplyr::select(as.data.frame(colData(se)), sampleID, cohort), by = "sampleID") %>%
  left_join(dplyr::select(tcga.meta, sampleID, tumor_grade), by = "sampleID") %>%
  mutate(Trajectory = factor(Trajectory, levels = names(traj.cols)))
stopifnot(!anyNA(ps$Trajectory), !anyNA(ps$cohort))
print(table(ps$cohort))

dc1.sign <- -sign(cor(ps$DC1, ps$R1))
pv <- project_view(cbind(dc1.sign * ps$DC1, ps$DC2, ps$DC3), eye = c(0.6, -1.9, 1.2))
ps <- bind_cols(ps, pv$xy)
ps.rand <- ps[sample(nrow(ps)), ]

th <- theme_classic(base_size = 8) +
  theme(text = element_text(size = 8, color = "black"), axis.text = element_text(size = 8, color = "black"),
        legend.text = element_text(size = 8), legend.title = element_text(size = 8),
        legend.key.size = unit(3, "mm"), strip.background = element_blank(),
        strip.text = element_text(size = 8, face = "bold"), plot.margin = margin(2, 2, 2, 2),
        plot.title = element_text(size = 8, face = "bold", hjust = 0.5))
proj.th <- theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                 legend.position = "bottom")
axis_key <- list(geom_segment(data = pv$key, aes(x = x, y = y, xend = xend, yend = yend), inherit.aes = FALSE,
                              linewidth = 0.4, arrow = arrow(length = unit(1.3, "mm"), type = "closed")),
                 geom_text(data = pv$key, aes(x = lx, y = ly, label = lab, hjust = hj, vjust = vj), inherit.aes = FALSE,
                           size = 8 / .pt, fontface = "bold"))


# Panel A — each CTP ####
a.long <- ps %>% pivot_longer(all_of(ctps), names_to = "CTP", values_to = "score") %>%
  mutate(CTP = factor(ctp.lab[CTP], levels = ctp.lab[ctps])) %>% slice_sample(prop = 1)
pA <- ggplot(a.long, aes(sx, sy, color = score)) + axis_key + geom_point(size = 0.15) +
  scale_color_viridis_c(limits = c(-4, 4), oob = squish, name = "CTPscore",
                        guide = guide_colorbar(barwidth = unit(2.5, "mm"), barheight = unit(1.5, "cm"))) +
  coord_equal(clip = "off") + facet_wrap(~ CTP, nrow = 1) + labs(x = NULL, y = NULL) +
  th + proj.th + theme(legend.position = "right", panel.spacing.x = unit(5, "mm"))


# Panel B — pseudotime; Panel C — dataset ####
pB <- ggplot(ps.rand, aes(sx, sy, color = DPT1)) + axis_key + geom_point(size = 0.25) +
  scale_color_viridis_c(name = "Pseudotime", guide = guide_colorbar(barwidth = unit(2, "cm"), barheight = unit(2.5, "mm"))) +
  coord_equal(clip = "off") + labs(title = "Pseudotime", x = NULL, y = NULL) + th + proj.th
pC <- ggplot(ps.rand, aes(sx, sy, color = cohort)) + axis_key + geom_point(size = 0.3, alpha = 0.85) +
  scale_color_manual(values = ds.cols, name = NULL) + coord_equal(clip = "off") +
  labs(title = "Dataset", x = NULL, y = NULL) + th + proj.th +
  guides(color = guide_legend(ncol = 1, override.aes = list(size = 2, alpha = 1)))


# Panel D — co-utilization ####
cl <- c("R1", "R2", "R4", "R3", "MP-Prolif")
d.df <- pairs %>% mutate(a = sub("_util$", "", program1), b = sub("_util$", "", program2),
                         lor = log2(odds_ratio), sig = replace_na(sig, ""))
d.df <- bind_rows(d.df, rename(d.df, a = b, b = a)) %>%
  mutate(a = factor(a, levels = cl), b = factor(b, levels = cl)) %>%
  filter(as.integer(a) > as.integer(b))
or_lim <- max(abs(d.df$lor))
pD <- ggplot(d.df, aes(b, a, fill = lor)) + geom_tile(color = "white") +
  geom_text(aes(label = sig), size = 8 / .pt) +
  scale_fill_gradient2(low = "yellow3", mid = "white", high = "cyan4", limits = c(-or_lim, or_lim), name = "log2(OR)",
                       guide = guide_colorbar(barwidth = unit(2, "cm"), barheight = unit(2.5, "mm"))) +
  scale_y_discrete(limits = rev) + coord_equal() + labs(x = NULL, y = NULL, title = "Co-utilization") +
  th + theme(axis.text.x = element_text(angle = 45, hjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
             legend.position = "bottom")


# Panel E — pseudotime by Fuhrman grade (TCGA) ####
grade.cols <- c(G1 = "#2E7D32", G2 = "#A5D6A7", G3 = "#FB8C00", G4 = "#C62828")
e.df <- ps %>% filter(tumor_grade %in% names(grade.cols)) %>% first_tcga_sample()
e.n  <- table(e.df$tumor_grade)
comps <- list(c("G1", "G2"), c("G2", "G3"), c("G3", "G4"))
e.test <- map_dfr(comps, function(cmp) {
  x <- filter(e.df, tumor_grade %in% cmp)
  tibble(group1 = cmp[1], group2 = cmp[2], p = wilcox.test(DPT1 ~ tumor_grade, data = x)$p.value)
})
write_csv(e.test, here(output.path, "figS8E_grade_wilcox.csv"))
print(e.n); print(e.test)

pE <- ggplot(e.df, aes(tumor_grade, DPT1, fill = tumor_grade)) +
  geom_boxplot(width = 0.7, alpha = 0.85, color = "gray30", linewidth = 0.3, outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 0.3, alpha = 0.35, color = "gray25") +
  stat_summary(fun = median, geom = "line", aes(group = 1), color = "black", linewidth = 0.5) +
  stat_summary(fun = median, geom = "point", color = "black", size = 1.2) +
  stat_compare_means(comparisons = comps, method = "wilcox.test", label = "p.signif",
                     size = 8 / .pt, tip.length = 0.01, vjust = 0.4) +
  scale_fill_manual(values = grade.cols, guide = "none") +
  scale_x_discrete(labels = paste0(names(e.n), "\nn=", e.n)) +
  labs(x = NULL, y = "Pseudotime", title = "Fuhrman grade (TCGA)") + th


# Panel F — TME CTPscores by maximal CTP x trajectory ####
f.df <- ps %>% bind_cols(as_tibble(t(CTPscore[tme, ps$sampleID]))) %>% first_tcga_sample() %>%
  rowwise() %>% mutate(max_ctp = ctps[which.max(c_across(all_of(ctps)))]) %>% ungroup() %>%
  mutate(max_ctp2 = factor(recode(max_ctp, R2 = "R2/R4", R4 = "R2/R4", MP_Prolif = "MP-Prolif"),
                           levels = c("R1", "R2/R4", "R3", "MP-Prolif"))) %>%
  pivot_longer(all_of(tme), names_to = "TME_Type", values_to = "Score") %>%
  mutate(TME_Type = factor(TME_Type, levels = tme))
f.rng <- f.df %>% group_by(TME_Type) %>% summarise(lo = min(Score), hi = max(Score), .groups = "drop")

trend_stats <- f.df %>% group_by(TME_Type, Trajectory) %>%
  summarise(n = n(), rho = cor(as.numeric(max_ctp2), Score, method = "spearman"),
            p.val = suppressWarnings(cor.test(as.numeric(max_ctp2), Score, method = "spearman"))$p.value,
            .groups = "drop") %>%
  left_join(f.rng, by = "TME_Type") %>%
  mutate(stars = case_when(p.val < 0.001 ~ "***", p.val < 0.01 ~ "**", p.val < 0.05 ~ "*", TRUE ~ "ns"),
         label = sprintf("ρ = %.2f %s", rho, stars),
         y_pos = hi + (hi - lo) * if_else(Trajectory == "BAP1-like", 0.30, 0.17))
arm_stats <- f.df %>% group_by(TME_Type, max_ctp2) %>%
  summarise(n = n(), p.val = wilcox.test(Score ~ Trajectory)$p.value, .groups = "drop") %>%
  left_join(f.rng, by = "TME_Type") %>%
  mutate(stars = case_when(p.val < 0.001 ~ "***", p.val < 0.01 ~ "**", p.val < 0.05 ~ "*", TRUE ~ ""),
         y_pos = hi + (hi - lo) * 0.05)
write_csv(dplyr::select(trend_stats, TME_Type, Trajectory, n, rho, p.val), here(output.path, "figS8F_TME_trend_spearman.csv"))
write_csv(dplyr::select(arm_stats, TME_Type, max_ctp2, n, p.val), here(output.path, "figS8F_TME_trajectory_wilcox.csv"))

pd <- position_dodge(width = 0.8)
pF <- ggplot(f.df, aes(max_ctp2, Score, fill = Trajectory)) +
  geom_boxplot(position = pd, width = 0.7, outlier.shape = NA, alpha = 0.55, linewidth = 0.3, color = "gray25") +
  geom_point(aes(color = Trajectory), position = position_jitterdodge(jitter.width = 0.12, dodge.width = 0.8),
             size = 0.15, alpha = 0.25, show.legend = FALSE) +
  stat_summary(aes(group = Trajectory, color = Trajectory), fun = median, geom = "line", position = pd, linewidth = 0.7) +
  geom_text(data = arm_stats, aes(max_ctp2, y_pos, label = stars), inherit.aes = FALSE, size = 8 / .pt) +
  geom_text(data = trend_stats, aes(x = 0.5, y = y_pos, label = label, color = Trajectory), inherit.aes = FALSE,
            hjust = 0, size = 8 / .pt, fontface = "bold", show.legend = FALSE) +
  facet_wrap(~ TME_Type, nrow = 1, scales = "free_y") +
  scale_fill_manual(values = traj.cols, name = NULL) + scale_color_manual(values = traj.cols, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.03, 0.08))) +
  labs(x = "Maximal CTP", y = "CTPscore") + th +
  theme(legend.position = "bottom", axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major.y = element_line(color = "gray92", linewidth = 0.3))


# Save ####
saveRDS(list(A = pA, B = pB, C = pC, D = pD, E = pE, F = pF), here(output.path, "FigS8_panels.rds"))

sessionInfo()

#' ---
#' title: Figure S13 — TS distribution by cohort and by TCGA stage
#' author: Roy Elias
#' date: 2026-05-08
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Stacked-bar plots of Transcriptomic Stage (TS) call frequency:
#'   A) across the three training cohorts (TCGA, IM151, JR101), tumor only
#'   B) across TCGA AJCC stage I-IV
#' Chi-square test reported in subtitle.
#'
#' Port of code/10.7.4_TS_Stage_Distribution.R. TS calls come from
#' rC3TP via 3.01_score_ctps_bulk.

library(here)
library(tidyverse)
library(scales)

here::i_am("code/figS13_TS_distribution.R")
output.path <- here("output/figS13_TS_distribution")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Inputs ####
meta  <- read_csv(here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv"),
                  show_col_types = FALSE)
calls <- readRDS(here("output/3.01_score_ctps_bulk/CTP_calls.rds")) %>% as_tibble()


# Tumor-only merged frame ####
clin <- meta %>%
  filter(type == "Tumor") %>%
  left_join(calls, by = "sampleID") %>%
  mutate(TS = if_else(is.na(TS), "Other", TS),
         TS = factor(TS, levels = c("Early", "Intermediate", "Late", "Other")))


# Plot helper ####
ts_colors <- c("Early"        = "darkgreen",
               "Intermediate" = "orange",
               "Late"         = "red",
               "Other"        = "gray70")

plot_ts_dist <- function(df, x_var, file_name, title_suffix) {
  df_clean <- df %>% filter(!is.na(.data[[x_var]]), !is.na(TS))
  chi <- chisq.test(table(df_clean[[x_var]], df_clean$TS))
  pval_text <- paste0("Chi-sq p = ", signif(chi$p.value, 3))

  p <- ggplot(df_clean, aes(x = .data[[x_var]], fill = TS)) +
    geom_bar(position = "fill", color = "black", width = 0.7, size = 0.3) +
    scale_y_continuous(labels = percent_format()) +
    scale_fill_manual(values = ts_colors) +
    theme_classic(base_size = 10) +
    labs(x = NULL, y = "Proportion", fill = "TS",
         title = paste("TS Distribution by", title_suffix),
         subtitle = pval_text) +
    theme(axis.text.x     = element_text(angle = 45, hjust = 1),
          legend.position = "right")

  ggsave(here(output.path, file_name),
         plot = p, width = 3.5, height = 3.5, device = "pdf")
  p
}


# Panel A: TS by cohort ####
clin <- clin %>%
  mutate(cohort = factor(cohort, levels = c("TCGA", "IM151", "JR101")))

plot_ts_dist(clin, "cohort", "TS_by_Cohort.pdf", "Cohort")


# Panel B: TS by TCGA stage ####
tcga <- clin %>%
  filter(cohort == "TCGA", !is.na(Stage)) %>%
  mutate(Stage = factor(Stage, levels = c("Stage I", "Stage II",
                                          "Stage III", "Stage IV")))

plot_ts_dist(tcga, "Stage", "TS_by_TCGA_Stage.pdf", "TCGA Stage")

sessionInfo()

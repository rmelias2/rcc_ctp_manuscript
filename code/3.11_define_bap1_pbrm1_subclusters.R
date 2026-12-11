#' ---
#' title: BAP1 / PBRM1 genotype-group subclusters
#' author: Roy Elias
#' date: 2026-10-20
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Samples with VHL status (1.05; one tumor per TCGA patient) are split into BAP1 / PBRM1 / DM / WT groups.
#' Within each group, samples are clustered on R1-R6 and MP-Prolif CTPscores
#' (3.01): Euclidean distance, Ward linkage (ward.D), dendsort ordering. The
#' PBRM1 and WT trees are each cut into five branches, grouped by predominant CTPs
#' into the subclusters shown in Fig 3C and S6.
#' Outputs:
#'   - group_dendrograms.rds  per-group hclust, used to draw Fig 3C
#'   - subcluster_key.csv     group × cluster (cutree order) → label, color
#'   - subclusters.csv        sample → group, subcluster, color, cohort

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(dendextend)

here::i_am("code/3.11_define_bap1_pbrm1_subclusters.R")
output.path <- here("output/3.11_define_bap1_pbrm1_subclusters")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)
source(here("code/functions/first_tcga_sample.R"))


# Inputs ####
zsc  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
mut  <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
meta <- as.data.frame(colData(readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))))

mut.matrix <- mut[, !is.na(mut["VHL", ])]
mut.matrix <- mut.matrix[, first_tcga_sample(tibble(sampleID = colnames(mut.matrix)))$sampleID]
groups <- case_when(mut.matrix["BAP1", ] == "Alt" & mut.matrix["PBRM1", ] == "Alt" ~ "DM",
                    mut.matrix["BAP1", ] == "Alt"                                 ~ "BAP1",
                    mut.matrix["PBRM1", ] == "Alt"                                ~ "PBRM1",
                    TRUE                                                          ~ "WT")
names(groups) <- colnames(mut.matrix)
print(table(groups))

ctps <- c("R1", "R2", "R3", "R4", "R5", "R6", "MP-Prolif")


# Ward clustering within each group ####
ward_tree <- function(m) {
  dendsort::dendsort(hclust(dist(m, method = "euclidean"), method = "ward.D"), type = "average")
}
dends <- map(set_names(c("BAP1", "PBRM1", "DM", "WT")), function(g) {
  s <- names(groups)[groups == g]
  ward_tree(t(zsc[ctps, s]))
})


# Subclusters of interest (clusters numbered left to right after cutting) ####
key <- tribble(
  ~BAP1_PBRM1, ~cluster, ~subcluster,      ~color,
  "PBRM1",     1,        "R1/R2",          "#1F78B4",
  "PBRM1",     2,        "R1/R2",          "#1F78B4",
  "PBRM1",     3,        "R1/R2",          "#1F78B4",
  "PBRM1",     4,        "R3/MP-Prolif",   "#33A02C",
  "PBRM1",     5,        "R3/MP-Prolif",   "#33A02C",
  "WT",        1,        "R1-R4",          "#6A3D9A",
  "WT",        2,        "MP-Prolif only", "#FF7F00",
  "WT",        3,        "R1-R4",          "#6A3D9A",
  "WT",        4,        "Other",          "#A65628",
  "WT",        5,        "R5/R6",          "#E31A1C"
)

subcl.df <- map_dfr(c("PBRM1", "WT"), function(g) {
  k  <- key %>% filter(BAP1_PBRM1 == g)
  cl <- cutree(as.dendrogram(dends[[g]]), k = nrow(k), order_clusters_as_data = FALSE)
  tibble(sampleID = names(cl), BAP1_PBRM1 = g, cluster = unname(cl))
}) %>%
  left_join(key, by = c("BAP1_PBRM1", "cluster")) %>%
  left_join(meta %>% dplyr::select(sampleID, cohort), by = "sampleID")
print(count(subcl.df, BAP1_PBRM1, subcluster))


# Save ####
saveRDS(dends, here(output.path, "group_dendrograms.rds"))
write_csv(key, here(output.path, "subcluster_key.csv"))
write_csv(subcl.df, here(output.path, "subclusters.csv"))

sessionInfo()

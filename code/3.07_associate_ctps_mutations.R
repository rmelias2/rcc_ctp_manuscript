#' ---
#' title: CTP × mutation logistic-regression associations across cohorts
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' For each cohort with both CTP z-scores and gene-level mutation calls,
#' fit a logistic regression of `mutation_status ~ CTP_zscore` separately
#' for every (CTP × gene) pair, BH-adjust p-values within cohort, and
#' write a tidy CSV. Cohorts:
#'   - IM151    (FMI panel, "mut" / "wt" + MITF_fus from TFE3/TFEB call)
#'   - TCGA     (kirc_mut_mat — Alt / Wt / NA)
#'   - JR101    (per-sample 0/1 mutation calls)
#'   - CheckMate009/010/025 (mutation columns in clinicogenomic; CDKN2A
#'     extracted from "Deletion_9p21.3")
#'   - TRACERx Renal (mutation columns in colData; CDKN2A extracted
#'     from "loss_9p")

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(broom)

here::i_am("code/3.07_associate_ctps_mutations.R")
output.path <- here("output/3.07_associate_ctps_mutations")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Helper: logistic regression for one CTP × gene pair ####
run_logistic <- function(df, ctp, gene) {
  df$gene_status <- df[[paste0(gene, "_mut")]]
  df <- df %>% filter(!is.na(gene_status))
  if (nrow(df) == 0 || sum(df$gene_status) == 0) return(NULL)

  ctp_q <- paste0("`", ctp, "`")
  fmla  <- as.formula(paste("gene_status ~", ctp_q))
  mod   <- try(glm(fmla, data = df, family = binomial), silent = TRUE)
  if (inherits(mod, "try-error")) return(NULL)

  broom::tidy(mod, conf.int = TRUE) %>%
    filter(term == ctp) %>%
    mutate(CTP = ctp, gene = gene) %>%
    dplyr::select(CTP, gene, estimate, conf.low, conf.high, p.value)
}

run_assoc <- function(zsc, gene_status_df, sampleID_col, cohort) {
  ctp_vars  <- rownames(zsc)
  zsc.df    <- as.data.frame(t(zsc), check.names = FALSE) %>%
    rownames_to_column(sampleID_col)

  df <- gene_status_df %>% inner_join(zsc.df, by = sampleID_col)
  gene_cols <- sub("_mut$", "", grep("_mut$", names(df), value = TRUE))

  res <- expand_grid(CTP = ctp_vars, gene = gene_cols) %>%
    mutate(model = pmap(list(CTP, gene), ~ run_logistic(df, ..1, ..2))) %>%
    dplyr::select(-c(CTP, gene)) %>%
    unnest(model) %>%
    mutate(adj.p = p.adjust(p.value, method = "BH"),
           cohort = cohort)
  res
}


# Inputs ####
se   <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
zsc  <- readRDS(here("output/3.01_score_ctps_bulk/CTP_zscores.rds"))
mut  <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))

# Convert "Alt"/"Wt"/NA → 1/0/NA, transpose to sample × gene with `_mut` suffix
mut_to_status <- function(m) {
  m2 <- ifelse(m == "Alt", 1L, ifelse(m == "Wt", 0L, NA_integer_))
  rownames(m2) <- paste0(rownames(m2), "_mut")
  as.data.frame(t(m2)) %>% rownames_to_column("sampleID")
}
mut_long <- mut_to_status(mut)

# Per-cohort subsets
meta <- as.data.frame(colData(se)) %>% filter(type != "Normal")

cohorts <- list(IM151 = "IM151", TCGA = "TCGA", JR101 = "JR101")
all_main <- map_dfr(names(cohorts), function(co) {
  ids <- meta$sampleID[meta$cohort == co]
  z   <- zsc[, intersect(ids, colnames(zsc))]
  rownames(z) <- gsub("-", "_", rownames(z))
  ms  <- mut_long %>% filter(sampleID %in% colnames(z))
  if (nrow(ms) == 0) return(NULL)
  run_assoc(z, ms, "sampleID", co)
})

write_csv(all_main, here(output.path, "main_cohorts_associations.csv"))


# CheckMate ####
cm_se  <- readRDS(here("output/1.11_dataprep_bulk_checkmate025/checkmate_se.rds"))
cm_zsc <- readRDS(here("output/3.05_score_ctps_checkmate/checkmate_zscores.rds"))
rownames(cm_zsc) <- gsub("-", "_", rownames(cm_zsc))

cm_meta <- as.data.frame(colData(cm_se)) %>%
  dplyr::rename(CDKN2A = Deletion_9p21.3) %>%
  filter(!is.na(VHL))

cm_goi <- c("VHL", "BAP1", "PBRM1", "TSC1", "PTEN", "TP53", "KDM5C", "CDKN2A")
cm_status <- cm_meta %>%
  dplyr::select(RNA_ID, all_of(cm_goi)) %>%
  mutate(across(all_of(cm_goi), ~ ifelse(. == "MUT", 1L,
                                  ifelse(. == "WT", 0L, NA_integer_))))
names(cm_status)[-1] <- paste0(names(cm_status)[-1], "_mut")

cm_assoc <- run_assoc(cm_zsc, cm_status, "RNA_ID", "CheckMate")
write_csv(cm_assoc, here(output.path, "checkmate_associations.csv"))


# TRACERx ####
tx_se  <- readRDS(here("output/1.12_dataprep_bulk_TRACERx/tracerx_se.rds"))
tx_zsc <- readRDS(here("output/3.06_score_ctps_tracerx/tracerx_zscores.rds"))
rownames(tx_zsc) <- gsub("-", "_", rownames(tx_zsc))

tx_meta <- as.data.frame(colData(tx_se)) %>%
  dplyr::rename(CDKN2A = loss_9p) %>%
  filter(!is.na(VHL))

tx_goi <- c("VHL", "BAP1", "PBRM1", "TSC1", "PTEN", "TP53", "KDM5C", "CDKN2A")
tx_status <- tx_meta %>%
  dplyr::select(sampleID, all_of(tx_goi)) %>%
  mutate(across(all_of(tx_goi), ~ ifelse(. != 0 & !is.na(.), 1L,
                                  ifelse(. == 0, 0L, NA_integer_))))
names(tx_status)[-1] <- paste0(names(tx_status)[-1], "_mut")

tx_assoc <- run_assoc(tx_zsc, tx_status, "sampleID", "TRACERx")
write_csv(tx_assoc, here(output.path, "tracerx_associations.csv"))

# NB: BH correction is applied per-cohort within each CSV.
# We deliberately do NOT pool main + validation cohorts before adjusting,
# since the discovery (TCGA / IM151 / JR101) and validation (CheckMate /
# TRACERx) sets address different statistical questions.

sessionInfo()

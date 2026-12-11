#' ---
#' title: Unified clinical metadata across cohorts
#' author: Roy Elias
#' date: 2024-04-29
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Build a single per-sample clinical/demographic data frame across the
#' three cohorts. Joins (a) the unified RNA-seq colData, (b) the unified
#' mutation matrix from `1.05_dataprep_bulk_unified_mutation`, and (c) per-cohort clinical
#' annotations (sex, stage, grade, IMDC risk, treatment arm, OS, PFS).

#### RAW DATA SOURCES ####
# - TCGA-CDR-SupplementalTableS1.xlsx — Liu et al. 2018 (Cell), TCGA
#   Pan-Cancer Clinical Data Resource: per-patient OS / PFS / DSS /
#   DFI calls. Source: https://gdc.cancer.gov/about-data/publications/
#   pancanatlas (TCGA-CDR-SupplementalTableS1.xlsx).
# - imm151 / jav_ren_101 clinical CSVs: see 1.02_dataprep_bulk_IM151 and 1.03_dataprep_bulk_JR101.
##########################

library(SummarizedExperiment)
library(here)
library(tidyverse)
library(readxl)

here::i_am("code/1.06_dataprep_bulk_unified_meta.R")
output.path <- here("output/1.06_dataprep_bulk_unified_meta")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# RNA + mutation backbone ####
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
rna.seq.manifest <- as.data.frame(colData(se))
rna.seq.manifest$RNA <- "Y"

mut.dat <- readRDS(here("output/1.05_dataprep_bulk_unified_mutation/all_cohorts_goi_mut_mat.rds"))
mut.df  <- as.data.frame(t(mut.dat)) %>% rownames_to_column("sampleID")

meta <- left_join(rna.seq.manifest, mut.df)
meta <- meta %>% mutate(
  DNAseq         = if_else(is.na(VHL),    "No", "Yes"),
  TFEB_TFE3_call = if_else(is.na(TFE3_TFEB_fusion), "No", "Yes"),
  CDKN2A_call    = if_else(is.na(CDKN2A), "No", "Yes")
)


# Per-cohort clinical ####
## IMmotion151
meta.imi151 <- read_csv(here("data/IM151/IMmotion151_clinical_anon_20201106.csv"), skip = 3)
meta.imi151 <- meta.imi151 %>%
  dplyr::rename(sampleID = RNASEQ_SAMPLE_ID, dnaID = FMI_SAMPLE_ID) %>%
  mutate(sex = if_else(SEX == "M", "Male", "Female"))
df1 <- meta.imi151 %>%
  dplyr::select(sampleID, sex, IMDC_RISK_SCORE, PFS_MONTHS, PFS_CENSOR, ARM) %>%
  mutate(ARM = if_else(ARM == "sunitinib", "S", "A/B"), Stage = "Stage IV")

## TCGA-KIRC + Pan-Cancer survival
tcga.meta <- read_tsv(here("output/1.01_dataprep_bulk_TCGA/TCGA.meta.tsv"))
survival  <- read_excel(here("data/PANCAN/raw_download/TCGA-CDR-SupplementalTableS1.xlsx"))

tcga.meta <- tcga.meta %>% filter(type == "Tumor")
## Carry sex annotation across same-patient samples
tcga.meta <- tcga.meta %>%
  group_by(ptID) %>%
  mutate(sex = if_else(is.na(sex), first(sex[!is.na(sex)]), sex)) %>%
  ungroup()
survival$ptID <- survival$bcr_patient_barcode
tcga.meta <- left_join(tcga.meta, dplyr::select(survival, ptID, OS, OS.time))
tcga.meta$OS.time <- as.numeric(tcga.meta$OS.time) / 30.25

df2 <- tcga.meta %>%
  dplyr::select(sampleID, ptID, sex, stage, tumor_grade, OS, OS.time) %>%
  dplyr::rename(Stage = stage, Grade = tumor_grade)

## JAVELIN Renal 101
JR101.meta <- read_csv(here("data/JR101/jav_ren_clin_data.csv")) %>%
  dplyr::rename(sampleID = ID) %>%
  mutate(sex = if_else(SEX == "M", "Male", "Female"))
df3 <- JR101.meta %>%
  dplyr::select(sampleID, sex, PFS_P, PFS_P_CNSR, TRT01P) %>%
  rename(PFS_MONTHS = PFS_P) %>%
  mutate(
    PFS_CENSOR = if_else(PFS_P_CNSR == 1, 0, 1),  # 0 = censored, 1 = event
    ARM        = if_else(TRT01P == "Sunitinib", "S", "A/A"),
    Stage      = "Stage IV"
  ) %>%
  dplyr::select(-PFS_P_CNSR, -TRT01P)


# Merge and clean ####
clin.meta <- bind_rows(df1, df2, df3)
meta <- left_join(meta, clin.meta)

meta <- meta %>%
  mutate(
    PFS_avail = if_else(!is.na(PFS_MONTHS), "Yes", "No"),
    OS_avail  = if_else(!is.na(OS),         "Yes", "No"),
    Grade     = if_else(Grade == "GX",      NA, Grade),
    Stage     = if_else(Stage == "Missing", NA, Stage)
  )

write_csv(meta, here(output.path, "fullcohortmeta.csv"))

sessionInfo()

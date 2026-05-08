#' ---
#' title: Data Prep — TCGA KIRC
#' author: Roy Elias
#' date: 2023-12-18
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---

#### RAW DATA SOURCES ####
# Files in data/TCGA/KIRC_tcga_biolinks/ are cached GDCprepare() outputs
# (SummarizedExperiment / data.frame / list objects) — *not* the raw
# per-case GDC downloads, which are the upstream STAR-Counts / MAF /
# segment / BCR Biotab files combined into a single object by
# TCGAbiolinks::GDCprepare. Details regarding download date and file are below:
#
#   kirc_rnaseq_se.rds                      2024-04-16
#     Transcriptome Profiling | Gene Expression Quantification
#     workflow.type = "STAR - Counts"  (assays: unstranded, stranded_*,
#     tpm_unstrand, fpkm_unstrand, fpkm_uq_unstrand)
#
#   kirc_maf.rds                            2024-04-29
#     Simple Nucleotide Variation | Aliquot Ensemble Somatic Variant
#     Merging and Masking (combined MAF across all callers)
#
#   KIRC_CNS_gene_lvl_CN_se.rds             2024-04-29
#     Copy Number Variation | Gene Level Copy Number
#     experimental.strategy = "Genotyping Array",  workflow.type = "ASCAT3"
#
#   KIRC_DNAcopy_segment_CN.rds             2024-05-21
#   KIRC_DNAcopy_segment_CN_manifest.csv    2024-05-22
#     Copy Number Variation | Masked Copy Number Segment
#     workflow.type = "DNAcopy"
#
#   clinical_bcr_biotabs.rds                2024-05-21
#     Clinical | BCR Biotab  (per-table list assembled from the BCR
#     biotab .txt files via read_tsv since GDCprepare on Biotab is buggy)
#
# - cytoband_table.tsv: UCSC Genome Browser cytoBand.txt (hg38).
##########################


#### GDC DOWNLOAD + GDCprepare SCRIPT ####
# The block below is the TCGAbiolinks pipeline that produced the
# cached .rds objects in data/TCGA/KIRC_tcga_biolinks/. It was executed
# on 2024-04-16 against the GDC Data Portal release
# current at that time. Re-running it will re-fetch from GDC and may
# return a slightly newer cohort. Commented out, the downstream script runs
# on Cached results.

# library(here)
# library(tidyverse)
# library(TCGAbiolinks)
# library(SummarizedExperiment)
#
# here::i_am("code/KIRC_tcga_biolinks.R")
# output.path <- here("output/KIRC_tcga_biolinks")
# if (!dir.exists(here(output.path))) dir.create(here(output.path))
#
# # The latest TCGAbiolinks may need this install path to fix GDCprepare:
# # BiocManager::install("BioinformaticsFMRP/TCGAbiolinksGUI.data")
# # BiocManager::install("ExperimentHub")
# # BiocManager::install("BioinformaticsFMRP/TCGAbiolinks")
#
# getProjectSummary("TCGA-KIRC")
#
# # Biospecimen — BCR Biotab ####
# query.obj <- GDCquery(project       = "TCGA-KIRC",
#                       data.category = "Biospecimen",
#                       data.format   = "BCR Biotab")
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
#
# # GDCprepare on BCR Biotab is buggy — assemble the .txt tables manually
# file_paths <- list.files(here("GDCdata/TCGA-KIRC/BioSpecimen/"),
#                          recursive = TRUE, full.names = TRUE,
#                          pattern = "\\.txt$")
# data_list <- list()
# for (file_path in file_paths) {
#   file_name    <- tools::file_path_sans_ext(basename(file_path))
#   cleaned_name <- gsub("nationwidechildrens\\.org_", "", file_name)
#   data_list[[cleaned_name]] <- read_tsv(file_path)
# }
# saveRDS(data_list, here(output.path, "biospecimens_bcr_biotabs.rds"))
#
#
# # Transcriptome — STAR-Counts ####
# query.obj <- GDCquery(project       = "TCGA-KIRC",
#                       data.category = "Transcriptome Profiling",
#                       data.type     = "Gene Expression Quantification",
#                       workflow.type = "STAR - Counts")
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
# se_obj <- GDCprepare(query = query.obj)
# saveRDS(se_obj, here(output.path, "kirc_rnaseq_se.rds"))
#
#
# # Simple Nucleotide Variation — Aliquot Ensemble Somatic MAF ####
# query.obj <- GDCquery(project       = "TCGA-KIRC",
#                       data.category = "Simple Nucleotide Variation")
# query.manifest <- getResults(query.obj)
# write.csv(query.manifest, here(output.path, "KIRC_maf_manifest.csv"))
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
# maf <- GDCprepare(query = query.obj)
# saveRDS(maf, here(output.path, "kirc_maf.rds"))
#
#
# # Copy Number — DNAcopy Masked CN Segment ####
# query.obj <- GDCquery(project              = "TCGA-KIRC",
#                       data.category        = "Copy Number Variation",
#                       data.type            = "Masked Copy Number Segment",
#                       workflow.type        = "DNAcopy")
# query.manifest <- getResults(query.obj)
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
# cn_seg <- GDCprepare(query = query.obj)
# saveRDS(cn_seg, here(output.path, "KIRC_DNAcopy_segment_CN.rds"))
# write.csv(query.manifest, here(output.path, "KIRC_DNAcopy_segment_CN_manifest.csv"))
#
#
# # Copy Number — ASCAT3 Allele-Specific CN Segment ####
# query.obj <- GDCquery(project               = "TCGA-KIRC",
#                       data.category         = "Copy Number Variation",
#                       data.type             = "Allele-specific Copy Number Segment",
#                       experimental.strategy = "Genotyping Array",
#                       workflow.type         = "ASCAT3")
# query.manifest <- getResults(query.obj)
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
# ascat_seg <- GDCprepare(query = query.obj)
# saveRDS(ascat_seg, here(output.path, "KIRC_ASCAT3_allele_specific_CN.rds"))
# write.csv(query.manifest, here(output.path, "KIRC_ASCAT3_allele_specific_CN_manifest.csv"))
#
#
# # Copy Number — ASCAT3 Gene-Level CN ####
# query.obj <- GDCquery(project               = "TCGA-KIRC",
#                       data.category         = "Copy Number Variation",
#                       data.type             = "Gene Level Copy Number",
#                       experimental.strategy = "Genotyping Array",
#                       workflow.type         = "ASCAT3")
# query.manifest <- getResults(query.obj)
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
# cn_gene <- GDCprepare(query = query.obj)
# saveRDS(cn_gene, here(output.path, "KIRC_CNS_gene_lvl_CN_se.rds"))
# write.csv(query.manifest, here(output.path, "KIRC_CNS_gene_lvl_CN_manifest.csv"))
#
#
# # Clinical — BCR Biotab ####
# query.obj <- GDCquery(project       = "TCGA-KIRC",
#                       data.category = "Clinical",
#                       data.format   = "BCR Biotab")
# GDCdownload(query = query.obj, method = "api", files.per.chunk = 10)
#
# # As above, GDCprepare on Biotab is buggy — read the .txt tables directly
# file_paths <- list.files(here("GDCdata/TCGA-KIRC/Clinical/"),
#                          recursive = TRUE, full.names = TRUE,
#                          pattern = "\\.txt$")
# data_list <- list()
# for (file_path in file_paths) {
#   file_name    <- tools::file_path_sans_ext(basename(file_path))
#   cleaned_name <- gsub("nationwidechildrens\\.org_", "", file_name)
#   data_list[[cleaned_name]] <- read_tsv(file_path)
# }
# saveRDS(data_list, here(output.path, "clinical_bcr_biotabs.rds"))
##############################################################################


library(SummarizedExperiment)
library(here)
library(tidyverse)
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)

source(here("code/functions/format_maf_to_matrix.R"))
source(here("code/functions/fileprep_cns_to_binned_matrix.R"))

here::i_am("code/1.01_dataprep_bulk_TCGA.R")
output.path <- here("output/1.01_dataprep_bulk_TCGA")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Transcript Data ####
tg_se <- readRDS(here("data/TCGA/KIRC_tcga_biolinks/kirc_rnaseq_se.rds"))

## Subset to TPM
tg_tpm <- SummarizedExperiment(
  assays  = list("tpm" = assays(tg_se)[["tpm_unstrand"]]),
  rowData = rowData(tg_se),
  colData = colData(tg_se)
)

## Remove low count genes (filterByExpr — min tpm of 2 in at least 1% of samples)
keep <- filterByExpr(assays(tg_tpm)[["tpm"]], min.count = 2,
                     min.total.count = 10, min.prop = 0.01)
sum(keep)
tg_tpm <- tg_tpm[keep, ]
median(colSums(assays(tg_tpm)[["tpm"]]))
dim(tg_tpm)

## Gene-ID lookup
##
## We use a frozen reference table (`data/curated/TCGA_gene_map.csv`)
## carried over from the original 00.1_dataprep_tcga.R run, instead of
## calling `clusterProfiler::bitr` against the live `org.Hs.eg.db`.
## Rationale: the manuscript's CoGAPS factor matrices in
## `data/<cohort>/cogaps_tuning/` were generated from per-cohort SEs
## whose `rowData$SYMBOL` came from a *specific snapshot* of
## org.Hs.eg.db. Newer versions of that database canonicalize symbols
## differently (e.g. ENSG00000112276 → "POPDC1" today, was "BVES"
## then) and drop SYMBOLs for some retired pseudogenes (NCF1C, CLEC18B).
## Freezing the original gene map makes the new SE's rownames /
## SYMBOL labels byte-identical to the inputs the CoGAPS NMF was run on.
gene_ids <- read_csv(here("data/curated/TCGA_gene_map.csv"), show_col_types = FALSE)

tg_tpm <- tg_tpm[rownames(tg_tpm) %in% gene_ids$gene_id, ]
gene_ids <- gene_ids %>% filter(gene_id %in% rownames(tg_tpm))


# New SummarizedExperiment ####
df <- as.data.frame(colData(tg_tpm))
meta <- data_frame(sampleID = df$barcode, type = df$sample_type, cohort = "TCGA")
meta <- meta %>% mutate(type = if_else(type == "Solid Tissue Normal", "Normal", "Tumor"))

rowdata_new <- gene_ids
tpm <- assays(tg_tpm)[["tpm"]]
logtpm <- log2(tpm + 1)
all(rownames(logtpm) == gene_ids$gene_id)
rownames(logtpm) <- gene_ids$ENSEMBL

se <- SummarizedExperiment(
  assays  = list("log2tpm" = logtpm),
  rowData = rowdata_new,
  colData = meta
)
write_rds(se, here(output.path, "TCGA_log2tpm_se.rds"))


# Patient Metadata ####
clinical <- read_rds(here("data/TCGA/KIRC_tcga_biolinks/clinical_bcr_biotabs.rds"))
clinical <- clinical[["clinical_patient_kirc"]]
clinical <- clinical[-c(1, 2), ]

clinical <- clinical %>% mutate(
  race = case_when(
    race == "BLACK OR AFRICAN AMERICAN" ~ "B",
    race == "WHITE" ~ "W",
    .default = "Other"
  ),
  age = as.numeric(age_at_initial_pathologic_diagnosis),
  tumor_grade = if_else(tumor_grade == "[Not Available]", "GX", tumor_grade),
  stage = if_else(ajcc_pathologic_tumor_stage == "[Discrepancy]", "Missing",
                  ajcc_pathologic_tumor_stage),
  sex = case_when(gender == "FEMALE" ~ "Female", .default = "Male")
)

clinical <- clinical %>% dplyr::select(bcr_patient_barcode, age, tumor_grade, stage, sex)
meta$ptID <- str_extract(meta$sampleID, "^[^-]+-[^-]+-[^-]+")
meta <- left_join(meta, clinical, by = c("ptID" = "bcr_patient_barcode"))

write_tsv(meta, here(output.path, "TCGA.meta.tsv"))


# Somatic Mutation Data ####
kirc_maf <- read_rds(here("data/TCGA/KIRC_tcga_biolinks/kirc_maf.rds"))
kirc_maf <- kirc_maf %>%
  mutate(
    ptID      = sub("^(([^-]*-){2}[^-]*).*", "\\1", Tumor_Sample_Barcode),
    sampleID  = sub("^(([^-]*-){3}[^-]*).*", "\\1", Tumor_Sample_Barcode),
    analyteID = str_sub(Tumor_Sample_Barcode, 20, 20)
  )

kirc_maf <- kirc_maf %>% filter(analyteID != "W") # WES only

## Drop duplicate samples per patient
samplelist <- unique(kirc_maf %>% dplyr::select(ptID, Tumor_Sample_Barcode))
samplelist <- samplelist %>% group_by(ptID) %>% slice_head()
kirc_maf <- kirc_maf %>% filter(Tumor_Sample_Barcode %in% samplelist$Tumor_Sample_Barcode)

write_rds(kirc_maf, here(output.path, "TCGA_mut_maf.rds"))

op <- format_maf_to_matrix(kirc_maf)
dim(op)
write_rds(op, here(output.path, "TCGA_mut_mat.rds"))


# Copy Number Segments ####
cns <- read_rds(here("data/TCGA/KIRC_tcga_biolinks/KIRC_DNAcopy_segment_CN.rds"))
cns <- cns %>% dplyr::rename(caseID = Sample)

cns.meta <- read_csv(here("data/TCGA/KIRC_tcga_biolinks/KIRC_DNAcopy_segment_CN_manifest.csv"))
cns.meta <- cns.meta %>% dplyr::rename(
  ptID     = cases.submitter_id,
  sampleID = sample.submitter_id,
  caseID   = cases
)

cns <- left_join(cns, dplyr::select(cns.meta, ptID, sampleID, caseID, sample_type))

cns.meta <- cns.meta %>% mutate(Type = if_else(str_detect(sample_type, "Normal"), "Normal", "Tumor"))
cns.meta <- cns.meta %>% filter(Type != "Normal")
cns.meta <- cns.meta %>% filter(sample_type != "Additional - New Primary")

## Drop duplicate cases per patient
cns.meta <- cns.meta %>% ungroup() %>% group_by(ptID) %>% slice_head()
cns <- cns %>% filter(sampleID %in% cns.meta$sampleID)


# Cytoband-binned CNA SummarizedExperiment ####
cns <- cns %>% mutate(Chromosome = paste0("chr", Chromosome))

cytoband <- read_tsv(here("data/copynumber/cytoband_table.tsv"))
cytoband <- cytoband %>% dplyr::rename(chr = chrom, start = chromStart, end = chromEnd)
cytoband$cytoband <- str_c(cytoband$chr, cytoband$name)

## Drop centromeric / variable-staining bands
cytoband <- cytoband %>% filter(chr %in% paste0("chr", 1:22),
                                !gieStain %in% c("acen", "gvar"))
cns <- cns %>% filter(Chromosome %in% paste0("chr", 1:22))

cytoband_gr <- GRanges(
  seqnames = cytoband$chr,
  ranges   = IRanges(cytoband$start + 1, cytoband$end),
  mcols    = cytoband
)
mat <- fileprep_cns_to_binned_matrix(
  cns.object   = cns,
  gr_object    = cytoband_gr,
  grange.mcol  = "mcols.cytoband",
  value        = "Segment_Mean"
)

cns.meta$sampleID <- factor(cns.meta$sampleID, levels = colnames(mat))
cns.meta <- cns.meta %>% arrange(sampleID) %>% dplyr::select(sampleID, everything())

cytoband_se <- SummarizedExperiment(
  assays  = list("cytoband_log2fold" = mat),
  colData = as.data.frame(cns.meta),
  rowData = cytoband
)
rowData(cytoband_se)$cytoband <- factor(rowData(cytoband_se)$cytoband)

saveRDS(cytoband_se, here(output.path, "cna_TCGA_cytoband.rds"))

sessionInfo()

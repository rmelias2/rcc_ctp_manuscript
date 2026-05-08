#' ---
#' title: Figure S6 — Per-cohort oncoprints + Fusion + CDKN2A status barplots
#' author: Roy Elias
#' date: 2025-05-01
#' output:
#'    html_document:
#'      toc: true
#'      highlight: zenburn
#' ---
#'
#' Per-cohort oncoprints for the top-25 mutated genes plus a fixed
#' panel of RCC genes of interest, restricted to COSMIC Cancer-Gene
#' Census genes:
#'   A.   IM151 oncoprint
#'   B.   TCGA-KIRC oncoprint
#'   C.   JR101 oncoprint
#'   D.   Fusion-status (TFE3/TFEB) barplot — IM151 vs TCGA, Fisher
#'   E.   CDKN2A status (Mut / Del / WT) barplot — IM151 vs TCGA, Fisher
#'
#' Direct port of the original code/10.6.8_Dataset_oncoprints.R with
#' minimal edits (path updates + selected-driver row names colored blue).

library(here)
library(tidyverse)
library(ComplexHeatmap)
library(SummarizedExperiment)
library(readxl)
library(ggpubr)
library(grid)

here::i_am("code/figS6_oncoprints_fusion_cdkn2a.R")
output.path <- here("output/figS6_oncoprints_fusion_cdkn2a")
if (!dir.exists(output.path)) dir.create(output.path, recursive = TRUE)


# Load Global Resources
se <- readRDS(here("output/1.04_dataprep_bulk_unified_se/log2tpm_se_unified_topgenes.rds"))
cosmic <- read_csv(here('data/curated/cosmic_Census_all.csv'), show_col_types = FALSE)
cosmic.genes <- cosmic$`Gene Symbol`

# Global Graphics Parameters
goi <- c("VHL", "BAP1", "PBRM1", "KDM5C", "TSC1", "PTEN", "TP53", "NF2", "SETD2")

col_onco = c("Alt" = "red")
alter_fun = list(
  background = function(x, y, w, h)
    grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = "#CCCCCC", col = NA)),
  "Alt" = function(x, y, w, h)
    grid.rect(x, y, w*0.9, h*0.9, gp = gpar(fill = col_onco["Alt"], col = NA)),
  "NA" = function(x, y, w, h) {
    grid.segments(x - w*0.4, y - h*0.4, x + w*0.4, y + h*0.4, gp = gpar(lwd = 2))
    grid.segments(x + w*0.4, y - h*0.4, x - w*0.4, y + h*0.4, gp = gpar(lwd = 2))
  }
)

# Helper: row-name colors — selected drivers (goi) in blue, others black.
goi_row_gp <- function(rownames_vec) {
  gpar(col = ifelse(rownames_vec %in% goi, "blue", "black"))
}


# 2. IMM151 ONCOPRINT -----------------------------------------------------

# Filter SE
imm151_se <- se[, se$cohort == "IM151"]

# Load Mutation Data
fmi_df <- read_csv(here('data/IM151/IMmotion151_fmi_anon_20200928.csv'),
                   col_types = cols(.default = "c"))

mat_imm <- fmi_df %>%
  column_to_rownames(var = names(.)[1]) %>%
  as.matrix()

# Standardize Mutations (Short-variant/Truncation -> Alt, Rest -> "")
keep_terms <- c("short-variant", "truncation")
mat_imm[] <- ifelse(mat_imm %in% keep_terms, "Alt", "")

# Filter for COSMIC Genes
mat_imm <- mat_imm[rownames(mat_imm) %in% cosmic.genes,]

# Calculate Top 25 Genes + GOI
top_imm <- names(sort(rowSums(mat_imm == "Alt"), decreasing = TRUE)[1:25])
final_genes_imm <- unique(c(goi, top_imm))
mat_final_imm <- mat_imm[final_genes_imm, ]

# Plot IMM151
p_imm <- oncoPrint(mat_final_imm, alter_fun = alter_fun, col = col_onco,
                   column_title = "IMM151",
                   row_names_gp  = goi_row_gp(rownames(mat_final_imm)))

pdf(file = here(output.path, "IMM151_oncoprint_topmutations.pdf"), width = 4, height = 5)
ComplexHeatmap::draw(p_imm)
dev.off()


# 3. TCGA-KIRC ONCOPRINT --------------------------------------------------

# Define Samples (One patient per row)
meta_tcga <- as.data.frame(colData(se)) %>%
  filter(cohort == "TCGA" & type == "Tumor") %>%
  select(sampleID) %>%
  mutate(ptID = sub("^(([^-]*-){2}[^-]*).*", "\\1", sampleID)) %>%
  group_by(ptID) %>% slice_head()

# Load Mutation Matrix
tcga_mat <- read_rds(here('output/1.01_dataprep_bulk_TCGA/TCGA_mut_mat.rds'))
colnames(tcga_mat) <- sub("^(([^-]*-){2}[^-]*).*", "\\1", colnames(tcga_mat))

# Filter Metadata to samples with mutation data
meta_tcga <- meta_tcga %>% filter(ptID %in% colnames(tcga_mat))

# Align & Process Matrix
mat_tcga_base <- tcga_mat[, meta_tcga$ptID]
mat_tcga_base[is.na(mat_tcga_base)] <- ""
mat_tcga_base[mat_tcga_base != ""]  <- "Alt"

# Filter for COSMIC Genes
mat_tcga_base <- mat_tcga_base[rownames(mat_tcga_base) %in% cosmic.genes,]

# Calculate Top 25 Genes + GOI
top_tcga <- names(sort(rowSums(mat_tcga_base == "Alt"), decreasing = TRUE)[1:25])
final_genes_tcga <- unique(c(goi, top_tcga))
mat_final_tcga <- mat_tcga_base[final_genes_tcga, ]

# Plot TCGA
p_tcga <- oncoPrint(mat_final_tcga, alter_fun = alter_fun, col = col_onco,
                    column_title = "TCGA-KIRC",
                    row_names_gp = goi_row_gp(rownames(mat_final_tcga)))

pdf(file = here(output.path, "TCGA_oncoprint_topmutations.pdf"), width = 4, height = 5)
ComplexHeatmap::draw(p_tcga)
dev.off()


# 4. JR101 ONCOPRINT ------------------------------------------------------

# Define Samples
jr_se <- se[, se$cohort == "JR101"]
jr_samples <- colnames(jr_se)

# Load Mutation Data
jr_df <- read_csv(here('data/JR101/JR_mutation_data.csv'),
                  col_types = cols(.default = "c"))
gene_col <- names(jr_df)[1]

# Convert to Matrix with De-duplication
mat_jr <- jr_df %>%
  distinct(!!sym(gene_col), .keep_all = TRUE) %>%
  column_to_rownames(var = gene_col) %>%
  as.matrix()

# Standardize ("1" -> "Alt", Rest -> "")
mat_jr[mat_jr == "1"] <- "Alt"
mat_jr[mat_jr != "Alt"] <- ""
mat_jr[is.na(mat_jr)] <- ""

# Filter for COSMIC Genes
mat_jr <- mat_jr[rownames(mat_jr) %in% cosmic.genes,]

# Align to SE Samples
common_samples <- intersect(jr_samples, colnames(mat_jr))
mat_jr <- mat_jr[, common_samples]

# Calculate Top 25 Genes + GOI
top_jr <- names(sort(rowSums(mat_jr == "Alt"), decreasing = TRUE)[1:25])
final_genes_jr <- unique(c(goi, top_jr))
mat_final_jr <- mat_jr[final_genes_jr, ]

# Plot JR101
p_jr <- oncoPrint(mat_final_jr, alter_fun = alter_fun, col = col_onco,
                  column_title = "JR101",
                  row_names_gp = goi_row_gp(rownames(mat_final_jr)))

pdf(file = here(output.path, "JR101_oncoprint_topmutations.pdf"), width = 4, height = 5)
ComplexHeatmap::draw(p_jr)
dev.off()


# 5. COMPARISON PLOT: CDKN2A STATUS ---------------------------------------

# --- TCGA Prep ---
tcga_meta_comp <- as.data.frame(colData(se)) %>%
  filter(cohort == "TCGA", type == "Tumor") %>%
  select(sampleID) %>%
  mutate(ptID = sub("^(([^-]*-){2}[^-]*).*", "\\1", sampleID))

# Genomic Data (Mut + CN)
tcga_mut_mat <- read_rds(here('output/1.01_dataprep_bulk_TCGA/TCGA_mut_mat.rds'))
colnames(tcga_mut_mat) <- sub("^(([^-]*-){2}[^-]*).*", "\\1", colnames(tcga_mut_mat))

cn_se  <- read_rds(here('data/TCGA/KIRC_tcga_biolinks/KIRC_CNS_gene_lvl_CN_se.rds'))
cn_mat <- assays(cn_se)[["copy_number"]]
rownames(cn_mat) <- rowData(cn_se)$gene_name
cn_ptIDs <- sub("^(([^-]*-){2}[^-]*).*", "\\1", colnames(cn_mat))

# Determine Status (TCGA)
tcga_status <- sapply(tcga_meta_comp$ptID, function(id) {
  # 1. Check Mut
  has_mut <- FALSE
  if (id %in% colnames(tcga_mut_mat) && "CDKN2A" %in% rownames(tcga_mut_mat)) {
    if (!is.na(tcga_mut_mat["CDKN2A", id])) has_mut <- TRUE
  }
  # 2. Check Del
  has_del <- FALSE
  if (id %in% cn_ptIDs) {
    idx <- which(cn_ptIDs == id)[1]
    val <- cn_mat["CDKN2A", idx]
    if (!is.na(val) && val <= 1) has_del <- TRUE
  }
  # 3. Check NA
  if (!id %in% colnames(tcga_mut_mat) && !id %in% cn_ptIDs) return("NA")

  if (has_mut) return("Mut")
  if (has_del) return("Del")
  return("WT")
})

df_tcga_cdkn2a <- data.frame(Dataset = "TCGA-KIRC", Status = tcga_status)

# --- IMM151 Prep ---
imm_meta_comp <- as.data.frame(colData(se)) %>%
  filter(cohort == "IM151") %>%
  select(sampleID)

imm_clin <- read_csv(here('data/IM151/IMmotion151_clinical_anon_20201106.csv'),
                     skip = 3, show_col_types = FALSE) %>%
  dplyr::rename(sampleID = RNASEQ_SAMPLE_ID, dnaID = FMI_SAMPLE_ID)

imm_meta_comp <- imm_meta_comp %>%
  left_join(imm_clin %>% select(sampleID, dnaID), by = "sampleID")

# Raw FMI Data for 'loss'/'deletion'
fmi_df_raw <- read_csv(here('data/IM151/IMmotion151_fmi_anon_20200928.csv'),
                       col_types = cols(.default = "c"))
cdkn2a_vec <- fmi_df_raw %>% filter(.[[1]] == "CDKN2A") %>% unlist()
cdkn2a_vec <- cdkn2a_vec[-1] # Remove gene name
names(cdkn2a_vec) <- names(fmi_df_raw)[-1]

# Determine Status (IMM151)
imm_status <- sapply(imm_meta_comp$dnaID, function(did) {
  if (is.na(did) || !did %in% names(cdkn2a_vec)) return("NA")
  val <- cdkn2a_vec[did]
  if (!is.na(val)) {
    if (val %in% c("short-variant", "truncation")) return("Mut")
    if (val %in% c("loss", "deletion", "rearrangement")) return("Del")
  }
  return("WT")
})

df_imm_cdkn2a <- data.frame(Dataset = "IMM151", Status = imm_status)

# --- Combine & Stats ---
plot_df_cdkn2a <- rbind(df_tcga_cdkn2a, df_imm_cdkn2a)
plot_df_cdkn2a$Status <- factor(plot_df_cdkn2a$Status, levels = c("WT", "Del", "Mut", "NA"))

stat_df_cdkn2a <- plot_df_cdkn2a %>%
  filter(Status != "NA") %>%
  mutate(is_altered = ifelse(Status %in% c("Mut", "Del"), "Altered", "WT"))

# Stats & Fisher
stats_summ_cdkn2a <- stat_df_cdkn2a %>%
  group_by(Dataset) %>%
  summarize(Total_Valid = n(),
            n_Altered = sum(is_altered == "Altered"),
            Fraction = n_Altered / Total_Valid,
            Label = paste0(round(Fraction * 100, 1), "%"))

fisher_res_c <- fisher.test(table(stat_df_cdkn2a$Dataset, stat_df_cdkn2a$is_altered))
p_val_text_c <- paste0("P = ", format.pval(fisher_res_c$p.value, digits = 3))

# --- Plot CDKN2A ---
label_pos_c <- plot_df_cdkn2a %>%
  filter(Status != "NA") %>%
  group_by(Dataset) %>%
  summarize(y_pos = n() + 20) %>%
  left_join(stats_summ_cdkn2a, by = "Dataset")

my_cols_cdkn2a <- c("Mut" = "firebrick", "Del" = "dodgerblue", "WT" = "grey80", "NA" = "white")

p_cdkn2a <- ggplot(plot_df_cdkn2a, aes(x = Dataset, fill = Status)) +
  geom_bar(position = "stack", color = "black", width = 0.6, size = 0.3) +
  geom_text(data = label_pos_c, aes(x = Dataset, y = y_pos, label = Label),
            inherit.aes = FALSE, vjust = 0, size = 3, fontface = "bold") +
  annotate("text", x = 1.5, y = max(label_pos_c$y_pos) + 70, label = p_val_text_c, size = 3) +
  annotate("segment", x = 1, xend = 2,
           y = max(label_pos_c$y_pos) + 40, yend = max(label_pos_c$y_pos) + 40) +
  scale_fill_manual(values = my_cols_cdkn2a) +
  labs(y = "Number of Patients", x = NULL) +
  theme_classic() +
  theme(axis.text = element_text(size = 8, color = "black"), legend.position = "right")

pdf(here(output.path, "CDKN2A_Status_Barplot_Stats.pdf"), width = 3, height = 3)
print(p_cdkn2a)
dev.off()


# 6. COMPARISON PLOT: FUSION STATUS ---------------------------------------

# --- TCGA Prep (tRCC) ---
trcc_df <- read_excel(here('data/TCGA/metadata_tRCC_study.xlsx'))
fusion_ids <- trcc_df %>% filter(Histology == "tRCC") %>% pull(`Patient ID`)

tcga_status_fus <- ifelse(tcga_meta_comp$ptID %in% fusion_ids, "Fusion", "WT")
df_tcga_fus <- data.frame(Dataset = "TCGA-KIRC", Status = tcga_status_fus)

# --- IMM151 Prep (Clinical) ---
imm_merged_fus <- imm_meta_comp %>%
  left_join(imm_clin %>% select(sampleID, TFE3_OR_TFEB_FUSION), by = "sampleID")

imm_status_fus <- sapply(imm_merged_fus$TFE3_OR_TFEB_FUSION, function(x) {
  if (is.na(x)) return("NA")
  if (x == TRUE) return("Fusion")
  return("WT")
})
df_imm_fus <- data.frame(Dataset = "IMM151", Status = imm_status_fus)

# --- Combine & Stats ---
plot_df_fus <- rbind(df_tcga_fus, df_imm_fus)
plot_df_fus$Status <- factor(plot_df_fus$Status, levels = c("WT", "Fusion", "NA"))

stat_df_fus <- plot_df_fus %>% filter(Status != "NA")

stats_summ_fus <- stat_df_fus %>%
  group_by(Dataset) %>%
  summarize(Total_Valid = n(),
            n_Fusion = sum(Status == "Fusion"),
            Fraction = n_Fusion / Total_Valid,
            Label = paste0(round(Fraction * 100, 1), "%"))

fisher_res_f <- fisher.test(table(stat_df_fus$Dataset, stat_df_fus$Status))
p_val_text_f <- paste0("P = ", format.pval(fisher_res_f$p.value, digits = 3))

# --- Plot Fusion ---
label_pos_f <- plot_df_fus %>%
  filter(Status != "NA") %>%
  group_by(Dataset) %>%
  summarize(y_pos = n() + 20) %>%
  left_join(stats_summ_fus, by = "Dataset")

my_cols_fus <- c("Fusion" = "#984EA3", "WT" = "grey80", "NA" = "white")

p_fus <- ggplot(plot_df_fus, aes(x = Dataset, fill = Status)) +
  geom_bar(position = "stack", color = "black", width = 0.6, size = 0.3) +
  geom_text(data = label_pos_f, aes(x = Dataset, y = y_pos, label = Label),
            inherit.aes = FALSE, vjust = 0, size = 3, fontface = "bold") +
  annotate("text", x = 1.5, y = max(label_pos_f$y_pos) - 70, label = p_val_text_f, size = 3) +
  annotate("segment", x = 1, xend = 2,
           y = max(label_pos_f$y_pos) - 100, yend = max(label_pos_f$y_pos) - 100) +
  scale_fill_manual(values = my_cols_fus) +
  labs(y = "Number of Patients", x = NULL) +
  theme_classic() +
  theme(axis.text = element_text(size = 8, color = "black"), legend.position = "right")

pdf(here(output.path, "Fusion_Status_Barplot.pdf"), width = 3, height = 3)
print(p_fus)
dev.off()

sessionInfo()

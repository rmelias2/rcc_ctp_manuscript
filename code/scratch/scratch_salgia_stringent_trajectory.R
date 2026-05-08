#' Side analysis: re-score Salgia spots with run_ctp(mode = "stringent")
#' and tabulate per-case % Unclassified / BAP1-like / PBRM1-like over
#' CC+Sarc spots. Compare against the manuscript inclusive-mode call.

library(Seurat)
library(here)
library(tidyverse)
library(rC3TP)

set.seed(1)
here::i_am("code/scratch/scratch_salgia_stringent_trajectory.R")

# Reuse the stitched matrix from the persisted withCTP object (its colnames
# match run_ctp output 1:1) so we don't re-stitch.
seurat_obj <- read_rds(here("output/3.09_score_ctps_salgia/salgia_visium_withCTP.rds"))

assays_obj  <- seurat_obj[["Spatial"]]
data_layers <- grep("^data\\.", Layers(assays_obj), value = TRUE)
mat.list    <- lapply(data_layers, function(ly) LayerData(assays_obj, layer = ly))
common_genes    <- Reduce(intersect, lapply(mat.list, rownames))
mat.list.common <- lapply(mat.list, function(m) m[common_genes, , drop = FALSE])
mat <- as.matrix(do.call(cbind, mat.list.common))

stringent <- run_ctp(mat, weights = ctp_weights,
                     alpha = 0.05, mode = "stringent",
                     n_perm = 10, seed = 1, verbose = FALSE)

stopifnot(all(stringent$calls$sampleID == colnames(seurat_obj)))

meta <- as.data.frame(seurat_obj@meta.data) %>%
  rownames_to_column("cell") %>%
  mutate(case_id = as.character(case_id),
         region  = as.character(region)) %>%
  left_join(stringent$calls %>%
              dplyr::rename(cell = sampleID,
                            CTPmax_strict     = CTPmax,
                            TS_strict         = TS,
                            Trajectory_strict = Trajectory),
            by = "cell")

tumor <- meta %>% filter(region %in% c("CC", "Sarc"))

# Stringent: NA Trajectory means CTPmax was "other" (no FDR-utilized RCC CTP).
tumor <- tumor %>%
  mutate(Traj_label = case_when(
    is.na(Trajectory_strict)            ~ "Unclassified",
    Trajectory_strict == "PBRM1-like"   ~ "PBRM1-like",
    Trajectory_strict == "BAP1-like"    ~ "BAP1-like",
    TRUE                                 ~ Trajectory_strict))

tab <- tumor %>%
  group_by(case_id, Traj_label) %>%
  tally() %>%
  group_by(case_id) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup() %>%
  dplyr::select(case_id, Traj_label, n, pct) %>%
  pivot_wider(names_from = Traj_label, values_from = c(n, pct), values_fill = 0) %>%
  mutate(case_total = n_PBRM1_like <- NULL)  # drop scratch

wide <- tumor %>%
  count(case_id, Traj_label) %>%
  group_by(case_id) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup() %>%
  pivot_wider(names_from = Traj_label, values_from = c(n, pct),
              values_fill = list(n = 0, pct = 0)) %>%
  mutate(total_spots = rowSums(across(starts_with("n_")))) %>%
  dplyr::select(case_id, total_spots,
                `n_BAP1-like`,    `pct_BAP1-like`,
                `n_PBRM1-like`,   `pct_PBRM1-like`,
                n_Unclassified,    pct_Unclassified) %>%
  arrange(`pct_PBRM1-like`)

cat("\n=== Stringent-mode Trajectory composition (CC + Sarc spots) ===\n")
print(as.data.frame(wide), row.names = FALSE)

# Compare borderline cases against the inclusive-mode call (manuscript).
borderline <- c("case4352", "case7447", "case7448")
cat("\n--- Borderline cases: stringent vs inclusive ---\n")
cmp <- tumor %>%
  filter(case_id %in% borderline) %>%
  mutate(Inclusive  = Trajectory,
         Stringent  = Traj_label) %>%
  count(case_id, Inclusive, Stringent) %>%
  group_by(case_id) %>%
  mutate(pct = round(100 * n / sum(n), 1)) %>%
  ungroup()
print(as.data.frame(cmp), row.names = FALSE)

#' Keep the first tumor specimen per TCGA patient
#'
#' First sampleID in sort order: primary tumor (01) before 05, vial A before B, earliest plate.
#' Non-TCGA rows pass through unchanged.
#' @param df data frame with a sampleID column
#' @param meta.path unified metadata (1.06) listing all TCGA tumor specimens
#' @return df without additional specimens from the same TCGA patient
first_tcga_sample <- function(df, meta.path = here::here("output/1.06_dataprep_bulk_unified_meta/fullcohortmeta.csv")) {
  extra <- readr::read_csv(meta.path, show_col_types = FALSE) %>%
    dplyr::filter(cohort == "TCGA", type == "Tumor") %>%
    dplyr::arrange(sampleID) %>%
    dplyr::filter(duplicated(ptID)) %>%
    dplyr::pull(sampleID)
  out <- df[!df$sampleID %in% extra, , drop = FALSE]
  cat("first_tcga_sample:", nrow(df), "->", nrow(out), "rows\n")
  out
}

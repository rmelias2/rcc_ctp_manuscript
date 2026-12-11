#' Assemble the unified bulk clinical frame with CTP utilization,
#' TS / Trajectory calls, and a BAP1/PBRM1 genomic group label.
#'
#' Reads the canonical artifacts (1.06 meta, 3.01 util/calls). Returns
#' one row per sampleID with all covariates needed by figure / table
#' scripts. No filters applied — caller decides cohort + tumor-only.

build_clinical_with_ctp <- function(meta_path,
                                    util_path,
                                    calls_path) {
  meta  <- readr::read_csv(meta_path, show_col_types = FALSE)
  util  <- readRDS(util_path)
  calls <- as_tibble(readRDS(calls_path))

  util_df <- as.data.frame(t(util)) %>%
    tibble::rownames_to_column("sampleID")

  out <- meta %>%
    dplyr::left_join(util_df, by = "sampleID") %>%
    dplyr::left_join(calls,   by = "sampleID") %>%
    dplyr::mutate(
      TS         = dplyr::if_else(is.na(TS), "Other", TS),
      TS         = factor(TS, levels = c("Early", "Intermediate", "Late", "Other")),
      Trajectory = dplyr::if_else(is.na(Trajectory), "Other", Trajectory),
      Trajectory = factor(Trajectory, levels = c("BAP1-like", "PBRM1-like", "Other")),
      .bap1_alt  = BAP1  %in% c("Alt", "MUT", "1", 1),
      .pbrm1_alt = PBRM1 %in% c("Alt", "MUT", "1", 1),
      .has_mut   = !(is.na(BAP1) | is.na(PBRM1)),
      BAP1_PBRM1 = dplyr::case_when(
        !.has_mut                   ~ NA_character_,
        .bap1_alt &  .pbrm1_alt     ~ "DM",
        .bap1_alt                   ~ "BAP1",
        .pbrm1_alt                  ~ "PBRM1",
        TRUE                        ~ "WT"),
      BAP1_PBRM1 = factor(BAP1_PBRM1, levels = c("WT", "PBRM1", "BAP1", "DM"))
    ) %>%
    dplyr::select(-.bap1_alt, -.pbrm1_alt, -.has_mut)

  out
}

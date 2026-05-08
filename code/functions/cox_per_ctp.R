#' Univariate and treatment-interaction Cox loops over a CTP set.
#'
#' Returns broom::tidy frames to feed forest-plot scripts. The covariate
#' name is back-tick-quoted in the formula so CTP labels with hyphens
#' (e.g. `MP-Prolif_util`) work.

cox_univariate_per_ctp <- function(data, time, event, covariates) {
  surv <- survival::Surv(data[[time]], data[[event]])
  data$.surv <- surv

  purrr::map(covariates, function(cov) {
    f <- as.formula(paste0(".surv ~ `", cov, "`"))
    survival::coxph(f, data = data) |>
      broom::tidy() |>
      dplyr::mutate(CTP = cov)
  }) |>
    purrr::list_rbind() |>
    dplyr::select(CTP, term, estimate, std.error, p.value, dplyr::everything())
}

cox_interaction_per_ctp <- function(data, time, event, treatment, covariates) {
  surv <- survival::Surv(data[[time]], data[[event]])
  data$.surv <- surv

  purrr::map(covariates, function(cov) {
    f <- as.formula(paste0(".surv ~ `", treatment, "` * `", cov, "`"))
    survival::coxph(f, data = data) |>
      broom::tidy() |>
      dplyr::filter(stringr::str_detect(term, ":")) |>
      dplyr::mutate(CTP = cov)
  }) |>
    purrr::list_rbind() |>
    dplyr::select(CTP, term, estimate, std.error, p.value, dplyr::everything())
}

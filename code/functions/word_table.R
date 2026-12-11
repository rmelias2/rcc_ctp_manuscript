#' Format a flextable for a Word supplementary table: Arial, compact rows, never wider than the page
#'
#' Column widths are sized to their content, then scaled down together if the table exceeds the text width.
#' @param ft a flextable.
#' @param size font size in points.
#' @param page.width usable text width in inches (6.5 portrait, 9 landscape).
#' @return the formatted flextable.
word_table <- function(ft, size = 9, page.width = 6.5) {
  if (!inherits(ft, "flextable")) stop("ft must be a flextable")
  ft <- ft %>% flextable::font(fontname = "Arial", part = "all") %>% flextable::fontsize(size = size, part = "all") %>%
    flextable::padding(padding.top = 1, padding.bottom = 1, part = "all") %>% flextable::autofit()
  w <- flextable::flextable_dim(ft)$widths
  if (w > page.width) ft <- flextable::width(ft, width = dim(ft)$widths * page.width / w)
  flextable::set_table_properties(ft, layout = "fixed")
}

#' Add a bold Arial line (table title or block heading) to an officer document
#'
#' @param doc an rdocx object.
#' @param txt text of the line.
#' @param size font size in points.
#' @return the rdocx object.
word_heading <- function(doc, txt, size = 10) {
  officer::body_add_fpar(doc, officer::fpar(officer::ftext(txt, officer::fp_text(bold = TRUE, font.size = size, font.family = "Arial"))))
}

#' Rows of a Cox model for a sectioned Word table
#'
#' Hazard ratios from gtsummary::tbl_regression with patients and events per level. Levels with an
#' inestimable (aliased) coefficient are dropped.
#' @param model a coxph fit with categorical covariates only.
#' @param label gtsummary label list.
#' @return a tibble: header (variable-label row), Characteristic, N, Events, HR, 95% CI, p-value.
cox_rows <- function(model, label = NULL) {
  tb <- gtsummary::tbl_regression(model, exponentiate = TRUE, label = label) %>%
    gtsummary::add_n(location = "level") %>% gtsummary::add_nevent(location = "level")
  b <- tb$table_body %>% dplyr::mutate(reference_row = dplyr::coalesce(reference_row, FALSE))
  if (any(b$row_type == "label" & !is.na(b$estimate))) stop("cox_rows handles categorical covariates only")
  b %>% dplyr::filter(row_type == "label" | reference_row | !is.na(estimate)) %>%
    dplyr::transmute(header = row_type == "label", Characteristic = label,
                     N = dplyr::if_else(header, "", as.character(n_obs)), Events = dplyr::if_else(header, "", as.character(n_event)),
                     HR = dplyr::case_when(header ~ "", reference_row ~ "—", TRUE ~ sprintf("%.2f", estimate)),
                     `95% CI` = dplyr::case_when(header ~ "", reference_row ~ "—", TRUE ~ sprintf("%.2f, %.2f", conf.low, conf.high)),
                     `p-value` = dplyr::if_else(header | reference_row, "", gtsummary::style_pvalue(p.value, digits = 3)))
}

#' One Word table with a shaded subsection row per group
#'
#' @param d a data frame with a `section` column, an optional logical `header` column (bold variable-label
#'   rows; the other rows are indented and italic) and the display columns.
#' @param size font size in points.
#' @param page.width usable text width in inches.
#' @return a flextable formatted by word_table().
section_table <- function(d, size = 9, page.width = 6.5) {
  if (!"section" %in% names(d)) stop("d needs a `section` column")
  cols <- setdiff(names(d), c("section", "header"))
  d$.row <- if ("header" %in% names(d)) ifelse(d$header, "label", "level") else "plain"
  body <- purrr::imap_dfr(split(d, forcats::fct_inorder(d$section)),
                          ~ dplyr::bind_rows(tibble::tibble(!!cols[1] := .y, .row = "section"), dplyr::mutate(.x, dplyr::across(dplyr::all_of(cols), as.character))))
  body[cols][is.na(body[cols])] <- ""
  sec <- which(body$.row == "section"); lev <- which(body$.row == "level")
  ft <- flextable::flextable(body, col_keys = cols) %>% flextable::bold(part = "header") %>%
    flextable::align(j = -1, align = "center", part = "all") %>%
    flextable::bold(i = which(body$.row %in% c("section", "label")), j = 1) %>%
    flextable::merge_h_range(i = sec, j1 = 1, j2 = length(cols)) %>% flextable::bg(i = sec, bg = "gray90") %>%
    flextable::align(i = sec, align = "left")
  if (length(lev)) ft <- ft %>% flextable::italic(i = lev, j = 1) %>% flextable::padding(i = lev, j = 1, padding.left = 14)
  word_table(ft, size = size, page.width = page.width)
}

#' Kaplan-Meier panel for publication figures (8 pt text, risk table, in-panel annotation)
#'
#' @param data data frame with time, event and group columns.
#' @param time,event column names; event 1 = event, 0 = censored.
#' @param group column name of a factor; its levels set legend and risk-table order.
#' @param cols named color vector keyed by group level.
#' @param xlab x-axis label.
#' @param label annotation text drawn inside the panel (NULL for none).
#' @param label.x,label.y,label.hjust annotation position (data units) and justification.
#' @param linetypes optional named linetype vector keyed by group level.
#' @param xmax optional upper x limit.
#' @param legend.title optional legend title.
#' @param label.vjust annotation vertical justification.
#' @param legend.nrow legend rows.
#' @param risktable.height risk-table height as a fraction of the panel (NULL for the ggsurvfit default).
#' @param legend.position legend position.
#' @param y.max upper y limit, above 1 to leave headroom for the annotation.
#' @param x.by x-axis break spacing when xmax is set (NULL for pretty breaks).
#' @param x.lo lower x limit when xmax is set.
#' @return a built ggsurvfit (patchwork) object.
km_panel <- function(data, time, event, group, cols, xlab, label = NULL,
                     label.x = 0, label.y = 0.02, label.hjust = 0, linetypes = NULL, xmax = NULL,
                     legend.title = NULL, label.vjust = 0, legend.nrow = 2, risktable.height = NULL,
                     legend.position = "top", y.max = 1, x.by = NULL, x.lo = 0) {
  if (!all(c(time, event, group) %in% names(data))) stop("time, event and group must be columns of data")
  data <- data %>% dplyr::mutate(.grp = droplevels(factor(.data[[group]])))
  if (!all(levels(data$.grp) %in% names(cols))) stop("cols must name every group level")
  f <- as.formula(paste0("survival::Surv(`", time, "`, `", event, "`) ~ .grp"))
  g <- ggsurvfit::survfit2(f, data = data) %>%
    ggsurvfit::ggsurvfit(linewidth = 0.5) +
    ggsurvfit::add_censor_mark(size = 1, alpha = 0.7) +
    ggsurvfit::add_risktable(risktable_height = risktable.height, risktable_stats = "n.risk", size = 8 / .pt,
                             theme = ggsurvfit::theme_risktable_default(axis.text.y.size = 8, plot.title.size = 8)) +
    scale_color_manual(values = cols, name = legend.title) +
    scale_y_continuous(limits = c(0, y.max), breaks = seq(0, 1, 0.25), labels = scales::percent_format(accuracy = 1), expand = c(0.01, 0),
                       guide = if (y.max > 1) guide_axis(cap = "upper") else waiver()) +
    labs(x = xlab, y = NULL) +
    theme_classic(base_size = 8) +
    theme(text = element_text(size = 8, color = "black"), axis.text = element_text(size = 8, color = "black"),
          legend.position = legend.position, legend.text = element_text(size = 8), legend.key.size = unit(3, "mm"),
          legend.margin = margin(0, 0, 0, 0), legend.box.margin = margin(0, 0, -4, 0), plot.margin = margin(2, 8, 2, 2)) +
    guides(color = guide_legend(nrow = legend.nrow, byrow = TRUE, title.position = "top"))
  if (!is.null(linetypes)) g <- g + aes(linetype = .grp) + scale_linetype_manual(values = linetypes, name = NULL)
  if (!is.null(xmax)) g <- g + scale_x_continuous(breaks = if (is.null(x.by)) pretty(c(0, xmax))[pretty(c(0, xmax)) <= xmax] else seq(0, xmax, x.by)) +
    coord_cartesian(xlim = c(x.lo, xmax))
  if (!is.null(label)) g <- g + annotate("text", x = label.x, y = label.y, label = label, hjust = label.hjust,
                                          vjust = label.vjust, size = 8 / .pt, lineheight = 0.9)
  ggsurvfit::ggsurvfit_build(g)
}

#' Cox HR line(s) for a KM annotation: each non-reference level vs the first level
#'
#' @return character vector, one "level vs ref: HR (low-high)" entry per level, plus a tidy table attribute.
cox_hr_lines <- function(data, time, event, group, drop = NULL) {
  d <- data %>% dplyr::mutate(.grp = droplevels(factor(.data[[group]])))
  if (!is.null(drop)) d <- d %>% dplyr::filter(!.grp %in% drop) %>% dplyr::mutate(.grp = droplevels(.grp))
  f <- survival::coxph(as.formula(paste0("survival::Surv(`", time, "`, `", event, "`) ~ .grp")), data = d)
  s <- summary(f)
  tab <- tibble::tibble(term = sub("^\\.grp", "", rownames(s$coefficients)), reference = levels(d$.grp)[1],
                        n = f$n, events = f$nevent, HR = s$conf.int[, 1], low = s$conf.int[, 3],
                        high = s$conf.int[, 4], p.value = s$coefficients[, 5])
  out <- sprintf("%s vs %s: HR %.2f (%.2f-%.2f)", tab$term, tab$reference, tab$HR, tab$low, tab$high)
  attr(out, "table") <- tab
  out
}

#' Log-rank p across all groups, formatted
logrank_p <- function(data, time, event, group) {
  lr <- survival::survdiff(as.formula(paste0("survival::Surv(`", time, "`, `", event, "`) ~ `", group, "`")), data = data)
  p <- 1 - pchisq(lr$chisq, length(lr$n) - 1)
  if (p < 0.001) sprintf("Log-rank p = %.1e", p) else sprintf("Log-rank p = %.3f", p)
}

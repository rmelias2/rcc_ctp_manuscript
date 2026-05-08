#' Multi-group Kaplan-Meier curve with global + per-pair log-rank p
#'
#' @param Data data frame with survival time/event + grouping column.
#' @param groups column name (string) holding group labels.
#' @param group_label legend title (default NULL).
#' @param survival_time column name with time-to-event (numeric).
#' @param survival_event column name with event indicator (1=event, 0=censor).
#' @param subset_label header for the risktable.
#' @param xaxis.label x-axis label.
#' @param plot_colors named vector of colors keyed by group level.
#' @param pval.x,pval.y,pval.hjust placement of the annotated p-values.
#' @param comparisons optional list of length-2 character vectors; each
#'   gets a pairwise log-rank line beneath the global p.
#'
#' @return a `ggsurvfit` plot.

survival_kmcurve_groups <- function(Data, groups, group_label = NULL,
                                    survival_time = "OS_months",
                                    survival_event = "OS_numeric",
                                    subset_label,
                                    xaxis.label = "Overall Survival (mo)",
                                    plot_colors = NULL,
                                    pval.x = 5, pval.y = 0.15, pval.hjust = 0,
                                    comparisons = NULL, ...) {

  format_pvalue <- function(p) {
    if (p < 0.001) format(p, scientific = TRUE, digits = 3) else sprintf("%.3f", p)
  }

  formula_str <- paste0("Surv(", survival_time, ", ", survival_event, ") ~ ", groups)

  sd_global <- survival::survdiff(as.formula(formula_str), data = Data)
  p_global  <- 1 - pchisq(sd_global$chisq, length(sd_global$n) - 1)
  anno_text <- paste0("Global p = ", format_pvalue(p_global))

  if (!is.null(comparisons) && is.list(comparisons)) {
    for (comp in comparisons) {
      if (length(comp) == 2) {
        sub_data <- Data[Data[[groups]] %in% comp, ]
        sd_pair  <- survival::survdiff(as.formula(formula_str), data = sub_data)
        p_pair   <- 1 - pchisq(sd_pair$chisq, length(sd_pair$n) - 1)
        comp_lab <- paste0(comp[1], " vs ", comp[2])
        anno_text <- paste0(anno_text, "\n", comp_lab, " p = ", format_pvalue(p_pair))
      }
    }
  }

  surv_obj <- ggsurvfit::survfit2(as.formula(formula_str), data = Data)

  g <- surv_obj %>% ggsurvfit::ggsurvfit(linewidth = 1, linetype_aes = FALSE) +
    ggsurvfit::add_risktable(
      risktable_stats   = c("n.risk"),
      stats_label       = paste0(subset_label, ", No. at risk"),
      size              = 2.5,
      risktable_height  = 0.25,
      theme = list(
        ggsurvfit::theme_risktable_default(axis.text.y.size = 8,
                                           plot.title.size  = 8),
        ggplot2::theme(plot.title = ggplot2::element_text(face = "bold")))) +
    ggsurvfit::add_censor_mark(size = 2, alpha = 0.8) +
    ggplot2::annotate("text", x = pval.x, y = pval.y, label = anno_text,
                      size = 3, hjust = pval.hjust, vjust = 1, lineheight = 1.1) +
    ggplot2::xlab(xaxis.label) +
    ggplot2::labs(color = group_label, linetype = group_label) +
    ggplot2::theme_classic() +
    ggplot2::scale_y_continuous(limits = c(0, 1),
                                labels = scales::percent,
                                expand = c(0.01, 0)) +
    ggplot2::theme(legend.position  = "top",
                   legend.key.width = ggplot2::unit(2, "lines"),
                   text             = ggplot2::element_text(size = 10),
                   axis.text.x      = ggplot2::element_text(size = 10),
                   axis.text.y      = ggplot2::element_text(size = 10))

  if (!is.null(plot_colors)) {
    g <- g + ggplot2::scale_color_manual(values = plot_colors)
  }
  g
}

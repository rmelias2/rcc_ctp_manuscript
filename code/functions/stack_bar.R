#' Stacked-bar composition plot with chi-square p and group totals (8 pt text)
#'
#' @param d data frame, one row per tumor.
#' @param x column name for the bars (rows with NA dropped).
#' @param fill column name of the category stacked within each bar.
#' @param cols named color vector keyed by fill level.
#' @param legend legend title.
#' @param min.label smallest fraction that gets a % label.
#' @param bar.width bar width.
#' @param dark.labels fill levels whose % labels are black instead of white.
#' @param y.top upper y limit; the p value sits just below it.
#' @return list(plot, p, counts).
stack_bar <- function(d, x, fill, cols, legend, min.label = 0.05, bar.width = 0.75, dark.labels = NULL, y.top = 1.16) {
  if (!all(c(x, fill) %in% names(d))) stop("x and fill must be columns of d")
  d <- d %>% dplyr::filter(!is.na(.data[[x]]), !is.na(.data[[fill]]))
  p <- suppressWarnings(chisq.test(table(d[[x]], d[[fill]])))$p.value
  fr <- d %>% dplyr::count(.data[[x]], .data[[fill]]) %>% dplyr::group_by(.data[[x]]) %>%
    dplyr::mutate(frac = n / sum(n)) %>% dplyr::ungroup()
  tot <- d %>% dplyr::count(.data[[x]], name = "total")
  p.lab <- if (p < 0.001) sprintf("p = %.1e", p) else sprintf("p = %.3f", p)
  g <- ggplot(fr, aes(.data[[x]], frac, fill = .data[[fill]])) +
    geom_col(color = "black", linewidth = 0.2, width = bar.width) +
    geom_text(aes(label = ifelse(frac >= min.label, paste0(round(100 * frac), "%"), "")),
              position = position_stack(vjust = 0.5), size = 8 / .pt, color = ifelse(fr[[fill]] %in% dark.labels, "black", "white"), fontface = "bold") +
    geom_text(data = tot, aes(.data[[x]], 1, label = total), inherit.aes = FALSE, vjust = -0.4, size = 8 / .pt) +
    annotate("text", x = (nrow(tot) + 1) / 2, y = y.top - 0.03, label = p.lab, size = 8 / .pt) +
    scale_fill_manual(values = cols, name = legend) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), breaks = seq(0, 1, 0.25),
                       expand = expansion(mult = c(0, 0.02))) +
    coord_cartesian(ylim = c(0, y.top), clip = "off") +
    labs(x = NULL, y = "Fraction of tumors") +
    theme_classic(base_size = 8) +
    theme(text = element_text(size = 8, color = "black"), axis.text = element_text(size = 8, color = "black"),
          legend.text = element_text(size = 8), legend.key.size = unit(3, "mm"), plot.margin = margin(2, 2, 2, 2))
  list(plot = g, p = p, counts = fr %>% dplyr::mutate(panel = paste(fill, "by", x)))
}

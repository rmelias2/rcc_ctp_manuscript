#' project_view - Orthographic projection of 3D coordinates onto a 2D view, with an axis key
#' @param coords n x 3 numeric matrix (columns plotted as axes 1-3)
#' @param eye camera position (plotly scene camera eye), length 3
#' @param up camera up vector, length 3. Default c(0, 0, 1)
#' @param axis.labels labels for the three axes
#' @return list: xy (tibble sx, sy) and key (tibble of axis arrows from a common origin, lower-left of the points)
#'
project_view <- function(coords, eye, up = c(0, 0, 1), axis.labels = c("DC1", "DC2", "DC3")) {
  if (ncol(coords) != 3) stop("coords must have 3 columns")
  cr <- function(a, b) c(a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
  f <- -eye / sqrt(sum(eye^2))
  r <- cr(f, up); r <- r / sqrt(sum(r^2))
  u <- cr(r, f)
  xy <- tibble::tibble(sx = as.vector(coords %*% r), sy = as.vector(coords %*% u))

  dirs <- t(sapply(1:3, function(k) { e <- c(0, 0, 0); e[k] <- 1; c(sum(e * r), sum(e * u)) }))
  len  <- 0.2 * diff(range(xy$sy))
  o    <- c(min(xy$sx) - 0.06 * diff(range(xy$sx)), min(xy$sy) - 0.02 * diff(range(xy$sy)))
  key  <- tibble::tibble(lab = axis.labels, x = o[1], y = o[2],
                         xend = o[1] + len * dirs[, 1], yend = o[2] + len * dirs[, 2],
                         lx = xend + c(0.04, 0.04, 0) * len, ly = yend + c(0, 0, 0.06) * len,
                         hj = c(0, 0, 0.5), vj = c(0.5, 0.5, 0))
  list(xy = xy, key = key)
}

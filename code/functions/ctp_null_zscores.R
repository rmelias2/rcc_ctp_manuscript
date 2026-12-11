#' Null CTP z-scores from gene-wise permutation
#'
#' Regenerates the permuted null that `rC3TP::ctp_zscore()` builds internally
#' (and discards after taking its mean / SD), and returns it on the z scale.
#' Used only for visualization purposes. 
#' 
#' @param mat Numeric gene x sample matrix (log2 TPM) with gene symbols as rownames.
#' @param weights Named list of CTP marker-gene weights (as for `rC3TP::ctp_score`).
#' @param n_perm Number of gene-wise permutations.
#' @param seed RNG seed.
#' @return CTP x (ncol(mat) * n_perm) matrix of null z-scores, with the per-CTP
#'   null mean / SD attached as attribute `null_params`.
ctp_null_zscores <- function(mat, weights, n_perm = 30, seed = 1) {
  if (!is.matrix(mat) || !is.numeric(mat)) stop("mat must be a numeric matrix")
  if (is.null(rownames(mat))) stop("mat must have row names (gene IDs)")

  needed <- unique(unlist(lapply(weights, rownames)))

  # Permute the full matrix (not just marker genes) so the RNG stream matches
  # ctp_zscore; score one permutation at a time to keep memory down.
  set.seed(seed)
  null.scores <- lapply(seq_len(n_perm), function(i) {
    perm <- t(apply(mat, 1, sample))
    rC3TP::ctp_score(perm[rownames(perm) %in% needed, , drop = FALSE], weights)
  })
  null.scores <- do.call(cbind, null.scores)

  null.mean <- rowMeans(null.scores, na.rm = TRUE)
  null.sd   <- matrixStats::rowSds(null.scores, na.rm = TRUE)

  null.z <- (null.scores - null.mean) / null.sd
  attr(null.z, "null_params") <- data.frame(ctp = rownames(null.scores),
                                            null_mean = null.mean,
                                            null_sd = null.sd,
                                            row.names = NULL,
                                            stringsAsFactors = FALSE)
  null.z
}

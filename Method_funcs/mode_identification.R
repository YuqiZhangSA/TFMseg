#' Identify the modes affected at each change point
#'
#' Compare the trace-normalised mode covariances in adjacent segments.
#'
#' @param fit A result from TFMseg() or TFMseg_global_lrv().
#' @param cps Change points to examine, given as the last observation before
#'   each change. The default uses the detected locations.
#' @param threshold Cutoff for the scaled statistic. The default is 3.8.
#' @param start,end First and last observations used for the comparison.
#' @return A list of matrices with modes in rows and change points in columns.
#'   zeta_mat contains the unscaled statistics, ratio_Tp the scaled statistics
#'   and changed the decisions. delta_Tp is the scaling factor and cp_vec
#'   contains the locations. With no detections the matrices have zero columns.
#' @examples
#' fit <- TFMseg(readRDS("data_example.rds")$X, tie_breaking = FALSE)
#' id_modes(fit)$changed
id_modes <- function(fit, cps = fit$est.cp, threshold = 3.8,
                     start = 1L, end = NULL) {
  G <- attr(fit, "factors", exact = TRUE)
  dimensions <- attr(fit, "dimensions", exact = TRUE)
  if (is.null(G) || is.null(dimensions))
    stop("Pass the complete fit returned by TFMseg() or TFMseg_global_lrv().")
  .identify_modes(G, dimensions, cps, threshold, start, end)
}

.identify_modes <- function(G, dimensions, cps, threshold = 3.8,
                            start = 1L, end = NULL) {
  K <- length(dimensions)
  n_time <- dim(G)[K + 1L]
  if (is.null(end)) end <- n_time
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold) || threshold < 0)
    stop("The mode threshold must be a non-negative number.")
  if (length(start) != 1L || length(end) != 1L ||
      !is.numeric(start) || !is.numeric(end) || !all(is.finite(c(start, end))) ||
      start != floor(start) || end != floor(end) ||
      start < 1L || start >= end || end > n_time)
    stop("Choose integer endpoints with 1 <= start < end <= T.")
  cps <- cps[!is.na(cps)]
  if (length(cps) && (!is.numeric(cps) || any(!is.finite(cps)) ||
                      any(cps != floor(cps)) || any(cps < 1 | cps >= n_time)))
    stop("Change points must be integers between 1 and T - 1.")
  cps <- sort(unique(as.integer(cps)))
  cps <- cps[cps > start & cps < end]
  bounds <- c(as.integer(start) - 1L, cps, as.integer(end))
  scale <- 1 / sqrt(n_time) + 1 / prod(dimensions)
  labels <- list(paste0("mode", seq_len(K)),
                 if (length(cps)) paste0("cp", seq_along(cps)) else NULL)
  statistic <- matrix(NA_real_, K, length(cps), dimnames = labels)

  for (k in seq_len(K)) {
    if (!length(cps)) break
    before <- .mode_covariance(G, k, bounds[1L], bounds[2L])
    for (j in seq_along(cps)) {
      after <- .mode_covariance(G, k, bounds[j + 1L], bounds[j + 2L])
      s0 <- sum(diag(before))
      s1 <- sum(diag(after))
      if (is.finite(s0) && s0 > 0 && is.finite(s1) && s1 > 0)
        statistic[k, j] <- norm(after / s1 - before / s0, type = "2")
      before <- after
    }
  }
  ratio <- statistic / scale
  list(zeta_mat = statistic, ratio_Tp = ratio,
       changed = is.finite(ratio) & ratio > threshold,
       delta_Tp = scale, cp_vec = cps)
}

# Average the mode-k products over (left, right].
.mode_covariance <- function(G, k, left, right) {
  rank <- dim(G)[k]
  S <- matrix(0, rank, rank)
  for (i in (left + 1L):right) {
    A <- matrix(.unfold_series(.time_slice(G, i), k), nrow = rank)
    S <- S + A %*% t(A)
  }
  S / (right - left)
}

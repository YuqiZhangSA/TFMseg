#' Detect change points in a tensor time series
#'
#' Estimate the factor numbers and projected pseudo-factors, then apply
#' seeded binary segmentation with interval-wise Bartlett standardisation.
#'
#' @param X Numeric array of size p1 x ... x pK x T, with time last.
#'   Use NA for missing entries in matrix or order-three tensor series.
#' @param ranks Factor numbers, one per mode. NULL estimates them by
#'   RTFA::TFM_FN (PE), or by tensorMiss for incomplete observations.
#'   For a vector series (a p x T matrix), supply the rank.
#' @param n_cps Known number of change points. Leave NULL to estimate it.
#' @param threshold Detection threshold when n_cps is NULL. By default
#'   use the calibrated threshold. The selection rule adds 0.005 to it.
#' @param trim Number of observations trimmed at either end of an interval.
#'   Defaults to floor(0.25 * T / log(T)).
#' @param bandwidth Maximum lag in the Bartlett estimator. The default is
#'   floor(T^0.15). Use zero for contemporaneous covariance only.
#' @param diagonal Use only the diagonal of the long-run covariance matrix.
#' @param single_interval Search only the full sample instead of seeded intervals.
#' @param tie_breaking Keep the original interval order when lengths tie (FALSE).
#'   Set TRUE to give priority to the larger statistic at equal lengths.
#' @return A data frame of change points (est.cp), statistics (val), interval
#'   endpoints (st, ed), trimming and diagnostics. A single NA in est.cp
#'   denotes no detections. The factors, ranks, loadings and dimensions are
#'   attributes of this data frame, so id_modes() can reuse the fit.
#'   Incomplete matrix series also return the tensorMiss reconstruction
#'   as attr(fit, "imputation"), with time last.
#' @examples
#' X <- readRDS("data_example.rds")$X
#' fit <- TFMseg(X, tie_breaking = FALSE)
#' fit$est.cp
#' attr(fit, "ranks")
TFMseg <- function(X, ranks = NULL, n_cps = NULL, threshold = NULL,
                   trim = NULL, bandwidth = NULL, diagonal = TRUE,
                   single_interval = FALSE, tie_breaking = FALSE) {
  .fit_tfm(X, ranks, n_cps, threshold, trim, bandwidth, diagonal,
           single_interval, tie_breaking, local = TRUE)
}

#' Detect change points using a single full-sample covariance estimate
#'
#' @inheritParams TFMseg
#' @param trim Defaults to round(0.25 * T / log(T)).
#' @param bandwidth Defaults to floor(T^0.25).
#' @return The same columns and attributes as TFMseg().
TFMseg_global_lrv <- function(X, ranks = NULL, n_cps = NULL, threshold = NULL,
                              trim = NULL, bandwidth = NULL, diagonal = TRUE,
                              single_interval = FALSE, tie_breaking = FALSE) {
  .fit_tfm(X, ranks, n_cps, threshold, trim, bandwidth, diagonal,
           single_interval, tie_breaking, local = FALSE)
}

.fit_tfm <- function(X, ranks, n_cps, threshold, trim, bandwidth, diagonal,
                     single_interval, tie_breaking, local) {
  dims <- dim(X)
  K <- length(dims) - 1L
  if (!is.numeric(X) || !K %in% 1:3 || any(dims < 1) || dims[K + 1L] < 3L)
    stop("Supply a numeric array with one to three modes and time last (T >= 3).")
  if (any(is.infinite(X))) stop("X contains infinite values.")
  if (!is.null(ranks) && (!is.numeric(ranks) || length(ranks) != K ||
      any(!is.finite(ranks)) || any(ranks != floor(ranks) | ranks < 1 | ranks > dims[1:K])))
    stop("Supply one positive integer rank per mode, no larger than its dimension.")
  if (is.null(ranks) && K == 1L) stop("Supply ranks for a vector series.")
  if (!is.null(threshold) && !is.null(n_cps))
    stop("Specify either n_cps or threshold.")
  if (!is.null(threshold) && (!is.numeric(threshold) || length(threshold) != 1L ||
                              is.na(threshold))) stop("Supply one numeric threshold.")
  for (x in list(n_cps, trim, bandwidth)) {
    if (!is.null(x) && (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
                       x < 0 || x != floor(x)))
      stop("n_cps, trim and bandwidth must be non-negative integers or NULL.")
  }
  for (x in list(diagonal, single_interval, tie_breaking)) {
    if (!is.logical(x) || length(x) != 1L || is.na(x))
      stop("diagonal, single_interval and tie_breaking must be TRUE or FALSE.")
  }
  if (isTRUE(single_interval) && !is.null(n_cps) && n_cps > 1)
    stop("The full interval yields at most one change point.")
  if (!is.null(trim) && 2 * trim >= dims[K + 1L])
    stop("Choose trim so that 2 * trim < T.")

  fit <- .estimate_factors(X, ranks)
  out <- .segment_factors(fit$G, n_cps, threshold, trim, bandwidth, diagonal,
                          single_interval, tie_breaking, local)
  attr(out, "dimensions") <- dims[seq_len(K)]
  attr(out, "ranks") <- fit$ranks
  attr(out, "factors") <- fit$G
  attr(out, "loadings") <- fit$loadings
  if (!is.null(fit$imputation)) attr(out, "imputation") <- fit$imputation
  out
}

# Projected PCA. For segment fits the full sample is centred before slicing.
.estimate_factors <- function(X, ranks = NULL, start = 1L,
                              end = tail(dim(X), 1L)) {
  p <- head(dim(X), -1L)
  K <- length(p)
  modes <- seq_len(K)
  if (anyNA(X)) {
    if (K < 2L) stop("The missing-data estimator requires two or three modes.")
    x <- aperm(.time_slice(X, start:end), c(K + 1L, modes))
    est <- tensorMiss::miss_factor_est(x, r = if (is.null(ranks)) 0 else ranks)
    time_last <- c(modes + 1L, 1L)
    fit <- list(G = aperm(est$Ft, time_last), ranks = as.vector(est$r),
                loadings = est$A)
    if (K == 2L) fit$imputation <- aperm(est$imputation, time_last)
    return(fit)
  }

  X <- .time_slice(.centre_series(X), start:end)
  n_time <- end - start + 1L
  if (is.null(ranks)) {
    x <- aperm(X, c(K + 1L, modes))
    ranks <- RTFA::TFM_FN(x, method = "PE")$factor.num
    rm(x)
  }
  names(ranks) <- paste0("r_mode", modes)
  initial <- lapply(modes, function(k) {
    Z <- matrix(.unfold_series(X, k), nrow = p[k])
    .leading_vectors(Z %*% t(Z) / n_time, ranks[k])
  })
  names(initial) <- paste0("Lambda_init_mode", modes)

  loadings <- lapply(modes, function(k) {
    if (K == 1L) return(initial[[k]])
    B <- Reduce(kronecker, rev(initial[-k]))
    Z <- .unfold_series(X, k)
    S <- matrix(0, p[k], p[k])
    for (i in seq_len(n_time)) {
      Xk <- matrix(.time_slice(Z, i), nrow = p[k])
      Y <- (1 / prod(p[-k])) * Xk %*% B
      S <- S + Y %*% t(Y)
    }
    .leading_vectors(S / (n_time * p[k]), ranks[k])
  })
  names(loadings) <- paste0("Lambda_proj_mode", modes)
  if (K == 1L) {
    G <- t(loadings[[1]]) %*% X / prod(p)
  } else {
    G <- matrix(0, prod(ranks), n_time)
    for (i in seq_len(n_time)) {
      g <- .time_slice(X, i)
      for (k in modes) g <- .mode_product(g, t(loadings[[k]]), k)
      G[, i] <- g / prod(p)
    }
    dim(G) <- c(ranks, n_time)
  }
  list(G = G, ranks = ranks, initial = initial, loadings = loadings)
}

.centre_series <- function(X) {
  modes <- seq_len(length(dim(X)) - 1L)
  sweep(X, modes, apply(X, modes, mean), "-")
}

.time_slice <- function(X, index) {
  fields <- rep(list(TRUE), length(dim(X)) - 1L)
  do.call(`[`, c(list(X), fields, list(index, drop = FALSE)))
}

.unfold_series <- function(X, k) {
  aperm(X, c(k, seq_along(dim(X))[-k]))
}

.mode_product <- function(X, A, k) {
  Z <- matrix(.unfold_series(X, k), nrow = dim(X)[k])
  Y <- array(A %*% Z, c(nrow(A), dim(X)[-k]))
  aperm(Y, order(c(k, seq_along(dim(X))[-k])))
}

.leading_vectors <- function(S, rank) {
  eigen(S, symmetric = TRUE)$vectors[, seq_len(rank), drop = FALSE] * sqrt(nrow(S))
}

.detection_threshold <- function(n_time, ranks, local = TRUE) {
  d <- sum(ranks * (ranks + 1L) / 2L)
  z <- log(n_time)
  if (local) {
    747.0283085 * sqrt(z) + 0.9132869 * sqrt(d) +
      5538.8887436 * sqrt(1 / z) + 5329.8863270 * log(z) / sqrt(z) -
      7984.4027860
  } else {
    209.8954613 * sqrt(z) + 0.7127491 * sqrt(d) +
      1566.8875353 * sqrt(1 / z) + 1572.7173337 * log(z) / sqrt(z) -
      2298.3882769
  }
}

.segment_factors <- function(G, n_cps = NULL, threshold = NULL, trim = NULL,
                             bandwidth = NULL, diagonal = TRUE,
                             single_interval = FALSE, tie_breaking = FALSE,
                             local = TRUE) {
  ranks <- head(dim(G), -1L)
  n_time <- tail(dim(G), 1L)
  if (is.null(trim)) {
    base <- 0.25 * n_time / log(n_time)
    trim <- if (local) floor(base) else round(base)
  }
  trim <- as.integer(trim)
  if (is.null(bandwidth)) {
    bandwidth <- if (local) floor(n_time^0.15) else floor(n_time^0.25)
  }
  if (is.null(n_cps) && is.null(threshold))
    threshold <- .detection_threshold(n_time, ranks, local)

  min_length <- if (local) 2 * trim + 1 else floor(0.5 * n_time / log(n_time))
  intervals <- if (single_interval) data.frame(st = 0, ed = n_time) else
    .seeded_intervals(n_time, min_length)
  products <- .factor_products(G, ranks, n_time)
  if (!local) {
    full <- do.call(rbind, lapply(products, .standardise,
                                 bandwidth = bandwidth, diagonal = diagonal, local = FALSE))
  }
  candidates <- lapply(seq_len(nrow(intervals)), function(i) {
    start <- intervals$st[i]
    end <- intervals$ed[i]
    index <- max(1, start):end
    if (length(index) < 2 * trim + 1L) return(NULL)
    if (local) {
      D <- do.call(rbind, lapply(products, function(Z) {
        .standardise(Z[, index, drop = FALSE], bandwidth, diagonal, TRUE)
      }))
    } else {
      D <- full[, index, drop = FALSE]
    }
    .single_cusum(D, start, end, trim)
  })
  candidates <- do.call(rbind, candidates)
  if (!nrow(intervals) || is.null(candidates)) stop("No interval satisfies the trimming rule.")
  .select_cps(candidates, n_time, n_cps, threshold, tie_breaking)
}

.seeded_intervals <- function(n_time, min_length) {
  layers <- floor(log(4 * log(n_time), base = 2))
  intervals <- lapply(seq_len(layers), function(h) {
    half <- as.double(n_time) / (2^h)
    i <- seq_len(floor(n_time / half) - 1L)
    a <- pmax(0, floor((i - 1) * half))
    b <- pmin(n_time, ceiling((i + 1) * half))
    keep <- b - a >= min_length
    data.frame(st = as.integer(a[keep]), ed = as.integer(b[keep]))
  })
  grid <- unique(do.call(rbind, intervals))
  grid[order(grid$st, grid$ed), , drop = FALSE]
}

.factor_products <- function(G, ranks, n_time) {
  lapply(seq_along(ranks), function(k) {
    r <- ranks[k]
    Z <- matrix(0, r * (r + 1) / 2, n_time)
    for (i in seq_len(n_time)) {
      if (length(ranks) == 1L) {
        S <- G[, i] %o% G[, i]
      } else {
        A <- matrix(.unfold_series(.time_slice(G, i), k), nrow = r)
        S <- A %*% t(A)
      }
      Z[, i] <- S[lower.tri(S, diag = TRUE)]
    }
    Z
  })
}

.standardise <- function(Z, bandwidth, diagonal, local) {
  n <- ncol(Z)
  lag_max <- min(bandwidth, n - 1L)
  centred <- sweep(Z, 1L, rowMeans(Z), "-")
  V <- centred %*% t(centred) / n
  for (lag in seq_len(lag_max)) {
    index <- seq_len(n - lag)
    C <- centred[, index, drop = FALSE] %*% t(centred[, index + lag, drop = FALSE]) / n
    V <- V + (1 - lag / (lag_max + 1)) * (C + t(C))
  }
  if (local) V <- (V + t(V)) / 2
  if (diagonal || nrow(V) == 1L) {
    values <- diag(V)
  } else {
    eig <- eigen(V, symmetric = TRUE)
    values <- eig$values
  }
  if (local) {
    positive <- values[is.finite(values) & values > 1e-8]
    lower <- if (length(positive)) min(positive) else 1e-8
    values[!is.finite(values) | values <= lower] <- lower
  } else if (diagonal) {
    if (any(values <= 0)) {
      positive <- values[values > 0]
      values[values <= 0] <- if (length(positive)) min(positive) else .Machine$double.eps
    }
  } else {
    values <- pmax(values, .Machine$double.eps)
  }
  W <- diag(1 / sqrt(values), nrow = nrow(V), ncol = nrow(V))
  if (!diagonal && nrow(V) > 1L) W <- W %*% t(eig$vectors)
  if (local) W %*% Z else W %*% centred
}

.single_cusum <- function(D, start, end, trim) {
  n <- ncol(D)
  stat <- numeric(n)
  total <- rowSums(D)
  left <- numeric(nrow(D))
  for (k in seq_len(n - 1L)) {
    left <- left + D[, k]
    delta <- (total - left) / (n - k) - left / k
    stat[k] <- sqrt((k * (n - k)) / n) * sqrt(sum(delta^2))
  }
  if (trim > 0L) {
    stat[seq_len(trim)] <- 0
    stat[(n - trim + 1):n] <- 0
  }
  best <- which.max(stat)
  data.frame(st = start, ed = end, est.cp = max(1, start) + best - 1,
             val = stat[best], trim = trim)
}

# Narrowest over threshold
.select_cps <- function(candidates, n_time, n_cps, threshold, tie_breaking) {
  width <- candidates$ed - candidates$st
  index <- if (tie_breaking) {
    order(width, -candidates$val, candidates$st, candidates$ed)
  } else order(width)
  x <- candidates[index, , drop = FALSE]
  take <- function(cutoff, limit = Inf) {
    available <- which(x$val >= cutoff)
    chosen <- integer()
    while (length(available) && length(chosen) < limit) {
      k <- available[1L]
      chosen <- c(chosen, k)
      available <- available[-1L]
      overlap <- x$st[available] < x$est.cp[k] & x$ed[available] >= x$est.cp[k]
      available <- available[!overlap]
    }
    chosen
  }

  if (is.null(n_cps)) {
    selected <- take(threshold + 5e-3)
  } else if (n_cps == 0L) {
    selected <- integer()
  } else {
    for (cutoff in sort(unique(x$val), decreasing = TRUE)) {
      selected <- take(cutoff, n_cps)
      if (length(selected) == n_cps) break
    }
    if (length(selected) != n_cps)
      stop("No threshold yields ", n_cps, " change points.")
  }

  if (length(selected)) {
    out <- x[selected[order(x$est.cp[selected])], , drop = FALSE]
  } else {
    out <- data.frame(est.cp = NA_integer_, val = NA_real_, st = NA_integer_,
                      ed = NA_integer_, trim = x$trim[1L])
  }
  known <- !is.null(n_cps) && n_cps > 0
  if (known) out$selected_threshold <- cutoff

  best <- x[which.max(x$val), ]
  other <- x$val[!(x$st %in% 0:1 & x$ed == n_time)]
  out$null_max <- best$val
  out$null_max_excl <- if (length(other)) max(other) else NA_real_
  out$null_max_len <- best$ed - best$st
  out$null_max_bound <- min(best$ed - best$est.cp, best$est.cp - best$st)
  out$null_max_st <- best$st
  out$null_max_ed <- best$ed
  out$null_max_cp <- best$est.cp

  if (known) {
    eligible <- which(x$val < cutoff)
    eligible <- eligible[order(-x$val[eligible])]
    free <- vapply(eligible, function(i) {
      all(out$est.cp - x$st[i] < log(n_time) | x$ed[i] - out$est.cp < log(n_time))
    }, logical(1))
    next_row <- x[eligible[free][1L], ]
    out$next_highest_threshold <- next_row$val
    out$next_len <- next_row$ed - next_row$st
    out$next_bound <- min(next_row$ed - next_row$est.cp, next_row$est.cp - next_row$st)
    out$next_st <- next_row$st
    out$next_ed <- next_row$ed
    out$next_cp <- next_row$est.cp
  }
  rownames(out) <- NULL
  out
}

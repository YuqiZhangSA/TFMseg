#' Change points in New York City taxi counts (Section 6.1)
#'
#' @param taxi The data in Real_data/data/taxi.rds. Each projected factor
#'   series comes from the 63-day rolling-demeaned counts.
#' @return Estimated locations and scaled mode statistics by rank, with the
#'   corresponding LR and TenSeg results for plotting.
analyse_taxi <- function(taxi) {
  dates <- taxi$dates
  ranks <- names(taxi$factors)

  runs <- lapply(ranks, function(rank) {
    G <- taxi$factors[[rank]]
    stopifnot(dim(G)[4] == length(dates))
    fit <- .segment_factors(G, local = TRUE, tie_breaking = TRUE)
    id <- .identify_modes(G, taxi$dimensions, fit$est.cp)

    r <- prod(dim(G)[1:3])
    list(changes = .mode_rows(id, rank, dates), lr = taxi$lr[[as.character(r)]])
  })
  .real_result(dates, ranks, runs, taxi$tenseg, taxi$cp_rank)
}

#' Change points in one Fama-French return series (Section 6.2)
#'
#' @param X Monthly returns in a 10 x 10 x 570 array, with time last.
#'   Keep the missing entries as NA.
#' @param workers Number of ranks to fit in parallel. Use one on Windows.
#' @return The same fields as analyse_taxi(), with the estimated factor numbers.
analyse_portfolios <- function(X, workers = 1L) {
  stopifnot(all(dim(X) == c(10, 10, 570)), anyNA(X))
  dates <- seq(as.Date("1974-01-01"), by = "month", length.out = dim(X)[3])
  ranks <- c("1-1", "2-2", "3-3", "1-2", "2-1", "1-3", "3-1", "2-3", "3-2")
  estimated <- tensorMiss::miss_factor_est(aperm(X, c(3, 1, 2)))$r

  run_rank <- function(rank) {
    r <- as.integer(strsplit(rank, "-", fixed = TRUE)[[1]])
    fit <- TFMseg(X, ranks = r, trim = 6, tie_breaking = TRUE)
    id <- id_modes(fit)
    completed <- attr(fit, "imputation")
    n <- length(dates)
    Y <- matrix(aperm(completed, c(3, 1, 2)), nrow = n)
    lr <- bs_LR_globaltrim(Y, tau_global = 0.1, min_size = round(n / log(n)),
                           r_est = prod(r), seed = 900L)
    list(changes = .mode_rows(id, rank, dates), lr = lr$cps,
         completed = if (rank == "2-2") completed)
  }

  runs <- parallel::mclapply(ranks, run_rank, mc.cores = workers, mc.set.seed = FALSE)
  failed <- vapply(runs, function(z) is.null(z) || inherits(z, "try-error"), logical(1))
  if (any(failed)) stop("Failed to fit ranks ", paste(ranks[failed], collapse = ", "))
  ten <- .portfolio_tenseg(runs[[match("2-2", ranks)]]$completed)
  out <- .real_result(dates, ranks, runs, ten$cps, ten$rank)
  out$estimated_ranks <- estimated
  out
}

.mode_rows <- function(id, rank, dates) {
  cp <- id$cp_vec
  data.frame(rank = rep(rank, length(cp)), est.cp = cp, date = dates[cp],
             t(id$ratio_Tp), row.names = NULL)
}

.real_result <- function(dates, ranks, runs, tenseg, cp_rank) {
  changes <- do.call(rbind, lapply(runs, `[[`, "changes"))
  lr <- lapply(runs, function(z) dates[z$lr])
  names(lr) <- ranks
  structure(list(dates = dates, ranks = ranks, changes = changes, lr = lr,
                 tenseg = dates[tenseg], cp_rank = cp_rank), class = "tfm_real")
}

# Select the CP rank by NORMO. Stop at the first redundant pair and use
# the preceding fit, so the temporal factors retain their original draw.
.portfolio_tenseg <- function(X, seed = 2026L, max_rank = 20L, delta = 0.7) {
  tensor <- rTensor::as.tensor(X)
  for (r in seq_len(max_rank)) {
    set.seed(seed + r)
    invisible(capture.output(
      fit <- rTensor::cp(tensor, num_components = r, max_iter = 25L, tol = 1e-5)
    ))
    if (r > 1L) {
      correlations <- lapply(fit$U, function(A) abs(cor(A)))
      avg <- Reduce(`+`, correlations) / 3
      if (any(avg[upper.tri(avg)] > delta, na.rm = TRUE)) break
    }
    temporal <- fit$U[[3L]]
  }
  set.seed(seed)
  fit <- ccid::detect.ic(X = temporal, approach = "infinity", scales = -1)
  list(rank = ncol(temporal), cps = sort(unique(as.integer(fit$changepoints))))
}

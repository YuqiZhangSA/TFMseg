#' Simulate change point detection and mode identification
#'
#' @param scenario "S0", "S1" or "S2".
#' @param dependent Use serially correlated factors and errors.
#' @param spacing "equal" or "unequal". Ignored under S0.
#' @param times Vector of sample sizes.
#' @param dimensions List of vectors (p1, p2, p3).
#' @param n_rep Number of replications per setting.
#' @param methods Any subset of "TFMseg", "oraclePZW" and "LR".
#' @param missing Apply the structured missingness pattern of Appendix D.5.
#' @param ranks,n_cps,threshold,bandwidth,diagonal,tie_breaking As in TFMseg().
#'   The simulations retain interval order for ties. oraclePZW always uses
#'   the true number of change points and LR estimates its own rank.
#' @param seed Seed for the first replication in every cell of the grid.
#' @param cache_dir Optional directory for resumable runs, one file per draw.
#' @param workers Number of local processes. Use one on Windows.
#' @return A simulation object. The original summary, table, results,
#'   cp_est_df and df_raw fields are retained. Use mode_summary() for
#'   identification and plot() for the figures.
simulate_detection <- function(scenario = "S1", dependent = TRUE,
                               spacing = c("equal", "unequal"),
                               times = c(400, 800, 1600, 3200),
                               dimensions = list(c(10, 10, 10), c(10, 10, 100),
                                                 c(10, 20, 40), c(20, 20, 20)),
                               n_rep = 100L, methods = NULL, missing = FALSE,
                               ranks = NULL, n_cps = NULL, threshold = NULL,
                               bandwidth = NULL, diagonal = TRUE, tie_breaking = FALSE,
                               seed = 901L, cache_dir = NULL, workers = 1L) {
  scenario <- match.arg(scenario, c("S0", "S1", "S2"))
  spacing <- match.arg(spacing)
  available <- c("TFMseg", "oraclePZW", "LR")
  if (scenario == "S0") available <- c("TFMseg", "LR")
  if (missing) available <- "TFMseg"
  if (is.null(methods)) methods <- available
  if (!length(methods) || !all(methods %in% available) || anyDuplicated(methods))
    stop("Choose distinct methods from ", paste(available, collapse = ", "), ".")
  design <- list(scenario = scenario, dependent = dependent, spacing = spacing,
                 missing = missing, methods = methods, ranks = ranks, n_cps = n_cps,
                 threshold = threshold, bandwidth = bandwidth, diagonal = diagonal,
                 tie_breaking = tie_breaking, seed = seed)
  cells <- .run_grid(times, dimensions, n_rep, design, .detection_draw,
                     cache_dir, workers)
  .collect_detection(cells, design, n_rep)
}

#' Summarise mode identification over correctly located TFMseg changes
#'
#' @param x Output of simulate_detection().
#' @param threshold Cutoff for the scaled mode statistic.
#' @param true_cps If TRUE, use all replications at the true locations.
#' @return TPR, FPR, their difference and the number of retained replications
#'   for each change point, time series length and tensor dimension.
mode_summary <- function(x, threshold = 3.8, true_cps = FALSE) {
  if (!"TFMseg" %in% x$design$methods || x$design$scenario == "S0")
    stop("Use TFMseg results from S1 or S2.")
  if (length(threshold) != 1L || !is.numeric(threshold) ||
      !is.finite(threshold) || threshold < 0) stop("Invalid mode threshold.")
  scores <- if (true_cps) x$true_scores else x$mode_scores
  truth <- .identifiable_modes(x$design$scenario)
  grid <- unique(x$df_raw[c("Time", "dim_obs")])
  grid <- grid[order(grid$Time, grid$dim_obs), ]
  rows <- lapply(seq_len(nrow(grid)), function(i) {
    z <- scores[scores$Time == grid$Time[i] & scores$dim_obs == grid$dim_obs[i], ]
    do.call(rbind, lapply(seq_along(truth), function(j) {
      a <- z[z$cp_index == j, ]
      hit <- is.finite(a$ratio_Tp) & a$ratio_Tp > threshold
      changed <- a$mode %in% truth[[j]]
      tpr <- if (nrow(a)) mean(hit[changed]) else NA_real_
      fpr <- if (nrow(a)) mean(hit[!changed]) else NA_real_
      data.frame(cp_index = j, TPR = tpr, FPR = fpr, J = tpr - fpr,
                 n_valid_reps = length(unique(a$sim)), Time = grid$Time[i],
                 dim_obs = grid$dim_obs[i])
    }))
  })
  do.call(rbind, rows)
}

.identifiable_modes <- function(scenario) {
  # Multiplication by 3I in mode 3 at the first S2 change cancels
  # under trace normalisation.
  if (scenario == "S2") list(1, 2, c(2, 3)) else list(1, 2, 3)
}

.detection_draw <- function(n_time, dimensions, sim, design) {
  seed <- design$seed + sim - 1L
  data <- simulate_tensor(design$scenario, n_time, dimensions, design$dependent,
                          design$spacing, seed)
  X <- data$X
  truth <- data$true_cp
  trim <- floor(0.25 * (n_time / log(n_time)))
  window <- max(1L, as.integer(round(2 * log(n_time))))

  run_one <- function(method) {
    start <- Sys.time()
    if (method == "TFMseg") {
      if (design$missing) {
        set.seed(seed)
        observed <- tensorMiss::miss_gen(aperm(X, c(4, 1:3)), type = "simul")
        X <- aperm(observed, c(2:4, 1))
      }
      fit <- TFMseg(X, ranks = design$ranks, n_cps = design$n_cps,
                    threshold = design$threshold, trim = trim,
                    bandwidth = design$bandwidth, diagonal = design$diagonal,
                    tie_breaking = design$tie_breaking)
      cps <- fit$est.cp
    } else if (method == "oraclePZW") {
      G <- .estimate_factors(X, design$ranks)$G
      core <- matrix(G, ncol = n_time)
      cps <- .segment_factors(core, n_cps = length(truth), trim = trim,
                              bandwidth = design$bandwidth, diagonal = design$diagonal,
                              tie_breaking = design$tie_breaking)$est.cp
    } else {
      Y <- matrix(aperm(X, c(4L, 1:3)), nrow = n_time)
      cps <- bs_LR_globaltrim(Y, tau_global = 0.1, min_size = 2 * trim + 1,
                              seed = seed)$cps
    }
    elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    cps <- sort(cps, na.last = NA)
    accurate <- vapply(truth, function(t) any(abs(cps - t) <= window), logical(1))
    result <- list(cps = cps, accuracy = accurate, time = elapsed)

    # Score each fit on its own data. Do not pool locations across methods
    # or regenerate an independent series with a different dependence setting.
    if (method == "TFMseg" && length(truth)) {
      result$true_scores <- id_modes(fit, cps = truth)$ratio_Tp
      if (length(cps) == length(truth) && all(accurate))
        result$mode_scores <- id_modes(fit)$ratio_Tp
    }
    result
  }
  setNames(lapply(design$methods, run_one), design$methods)
}

.collect_detection <- function(cells, design, n_rep) {
  methods <- design$methods
  q <- length(.cp_fractions(design$scenario, design$spacing))
  results <- list()
  cp_rows <- raw_rows <- list()
  for (method in methods) for (cell in cells) {
    i <- length(results) + 1L
    time <- cell$Time
    dims <- paste(cell$dim_obs, collapse = "x")
    runs <- lapply(cell$draws, `[[`, method)
    scaled <- lapply(runs, function(z) z$cps / time)
    seconds <- vapply(runs, `[[`, numeric(1), "time")
    diff <- lengths(scaled) - q
    freq <- cbind(le_m2 = diff <= -2L, m1 = diff == -1L, m0 = diff == 0L,
                  p1 = diff == 1L, ge_p2 = diff >= 2L)
    storage.mode(freq) <- "integer"
    acc <- matrix(NA_real_, n_rep, 3)
    if (q) {
      acc <- do.call(rbind, lapply(runs, `[[`, "accuracy"))
      storage.mode(acc) <- "integer"
    }
    colnames(acc) <- paste0("acc", 1:3)
    raw <- data.frame(rep_id = seq_len(n_rep), freq, acc, time = seconds)
    shape <- if (method == "LR") "--" else if (design$diagonal) "diag" else "full"
    rule <- if (method == "oraclePZW" ||
                (method == "TFMseg" && !is.null(design$n_cps))) "oracle" else "fixed"
    results[[i]] <- list(method = method, Time = time, dim_obs = cell$dim_obs,
                         freq_summary = unname(colMeans(freq)),
                         accuracy_summary = if (q) unname(colMeans(acc)) else numeric(),
                         cp_est_scaled = scaled, rep_raw = raw, V_shap = shape,
                         Threshold_type = rule, time_sec = seconds)
    raw_rows[[i]] <- data.frame(Time = time, dim_obs = dims, method = method, raw)
    group <- if (method == "LR") "LR" else paste0(method, ": ", rule, ", ", shape)
    cp_rows[[i]] <- data.frame(
      scaled_cp = unlist(lapply(scaled, function(z) if (length(z)) z else NA_real_)),
      sim = rep(seq_len(n_rep), pmax(1L, lengths(scaled))), Time = time,
      dim_obs = dims, V_shap = switch(shape, diag = "Diagonal", full = "Full", "--"),
      method = method, threshold = rule, Group = group
    )
  }
  raw <- do.call(rbind, raw_rows)
  cp <- do.call(rbind, cp_rows)
  summary <- .detection_summary(results)
  counts <- aggregate(rep_id ~ Time + dim_obs + method, raw, length)
  names(counts)[4L] <- "n"
  scores <- function(field) {
    blank <- data.frame(sim = integer(), Time = integer(), dim_obs = character(),
                        cp_index = integer(), mode = integer(), ratio_Tp = numeric())
    if (!q || !"TFMseg" %in% methods) return(blank)
    entries <- lapply(cells, function(cell) {
      values <- lapply(cell$draws, function(r) r$TFMseg[[field]])
      keep <- which(lengths(values) > 0)
      if (!length(keep)) return(NULL)
      data.frame(sim = rep(keep, each = 3L * q), Time = cell$Time,
                 dim_obs = paste(cell$dim_obs, collapse = "x"),
                 cp_index = rep(seq_len(q), each = 3L), mode = 1:3,
                 ratio_Tp = unlist(values[keep], use.names = FALSE))
    })
    do.call(rbind, c(list(blank), entries))
  }
  out <- list(summary = summary, results = results,
              table = .detection_html(summary, n_rep),
              cp_est_scaled = do.call(c, lapply(results, `[[`, "cp_est_scaled")),
              cp_est_df = cp, df_raw = raw, check_counts = counts,
              mode_scores = scores("mode_scores"), true_scores = scores("true_scores"),
              design = design, n_rep = n_rep)
  class(out) <- "tfm_sim"
  out
}

.detection_summary <- function(results) {
  rows <- lapply(results, function(z) {
    data.frame(Time = z$Time, dim_obs = paste(z$dim_obs, collapse = "x"),
               Method = z$method,
               Threshold = if (z$method == "LR") "--" else z$Threshold_type,
               LRV = switch(z$V_shap, diag = "Diagonal", full = "Full", "--"),
               t(z$freq_summary), t(z$accuracy_summary[1:3]),
               mean(z$time_sec), sd(z$time_sec))
  })
  tab <- do.call(rbind, rows)
  names(tab) <- c("Time", "dim_obs", "Method", "Threshold", "LRV",
                  "$\\leq -2$", "$-1$", "$0$", "$1$", "$\\geq 2$",
                  "$j = 1$", "$j = 2$", "$j = 3$", "Mean time (s)", "SD time (s)")
  tab$Method <- factor(tab$Method, levels = c("TFMseg", "oraclePZW", "FMseg", "LR"))
  tab[order(tab$Time, tab$dim_obs, tab$Method), ]
}

.detection_html <- function(tab, n_rep) {
  knitr::kable(tab, "html", escape = FALSE, row.names = FALSE) |>
    kableExtra::kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                              full_width = FALSE) |>
    kableExtra::add_header_above(c(" " = 5, "$\\widehat{m} - m$" = 5,
                                   "Accuracy" = 3, "Runtime (s)" = 2), escape = FALSE) |>
    kableExtra::add_footnote(paste("Summary of change point estimation over",
                                    n_rep, "realisations"), notation = "none")
}

# Keep the same number and accuracy conditions for each method separately.
.accurate_cps <- function(x) {
  raw <- x$df_raw
  hits <- rowSums(raw[paste0("acc", 1:3)], na.rm = TRUE)
  rows <- raw[raw$m0 == 1L & hits == 3L, ]
  key <- function(data, id) paste(data$Time, data$dim_obs, data$method, id)
  cp <- x$cp_est_df
  cp[key(cp, cp$sim) %in% key(rows, rows$rep_id), , drop = FALSE]
}

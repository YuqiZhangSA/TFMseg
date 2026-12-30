#' Compare segment-wise and mode-informed loading estimates under S3
#'
#' @inheritParams simulate_detection
#' @param mode_threshold Cutoff for the scaled mode statistic.
#' @param true_cps Use the true change location for estimation.
#' @return Loading errors by mode and replication, together with the
#'   original error_table, id_table, meta_all and by_setting summaries.
simulate_loadings <- function(times = c(400, 800, 1600, 3200),
                              dimensions = list(c(10, 10, 10), c(10, 10, 100),
                                                c(10, 100, 10), c(100, 10, 10)),
                              n_rep = 100L, dependent = FALSE, ranks = NULL,
                              threshold = NULL, mode_threshold = 3.8,
                              bandwidth = NULL, diagonal = TRUE, tie_breaking = FALSE,
                              true_cps = FALSE, seed = 901L,
                              cache_dir = NULL, workers = 1L) {
  design <- list(scenario = "S3", dependent = dependent, spacing = "single",
                 missing = FALSE, methods = "TFMseg", ranks = ranks, threshold = threshold,
                 mode_threshold = mode_threshold, bandwidth = bandwidth,
                 diagonal = diagonal, tie_breaking = tie_breaking,
                 true_cps = true_cps, seed = seed)
  cells <- .run_grid(times, dimensions, n_rep, design, .loading_draw, cache_dir, workers)
  out <- .collect_loadings(cells)
  out$design <- design
  out$n_rep <- n_rep
  class(out) <- "tfm_sim"
  out
}

.loading_draw <- function(n_time, dimensions, sim, design) {
  data <- simulate_tensor("S3", n_time, dimensions, design$dependent,
                          seed = design$seed + sim - 1L)
  X <- data$X
  truth <- data$true_cp
  full <- .estimate_factors(X, design$ranks)
  detected <- .segment_factors(full$G, threshold = design$threshold,
                               bandwidth = design$bandwidth, diagonal = design$diagonal,
                               tie_breaking = design$tie_breaking, local = TRUE)
  cps <- sort(unique(as.integer(detected$est.cp)))
  valid <- length(cps) == 1L && abs(cps - truth) <= max(1L, round(2 * log(n_time)))
  result <- list(valid = valid || design$true_cps, theta_true = truth,
                 cp_hat = NA_integer_, cp_used = NA_integer_, cp_hat_all = cps,
                 cp_err = NA_integer_, changed_hat = rep(NA, 3),
                 mode_id_correct = rep(NA, 3), r_hat_full = as.integer(full$ranks),
                 r_hat_pre = rep(NA_integer_, 3), r_hat_post = rep(NA_integer_, 3),
                 loss_mode = NULL)
  if (!result$valid) return(result)

  cp <- if (design$true_cps) truth else cps[1L]
  id <- .identify_modes(full$G, dimensions, cp, design$mode_threshold)
  changed <- as.logical(id$changed[, 1L])
  before <- .estimate_factors(X, end = cp)
  after <- .estimate_factors(X, start = cp + 1L)
  true_before <- data$loadings_hist[[1L]]
  true_after <- data$loadings_hist[[truth + 1L]]
  centred <- .centre_series(X)

  # Match the first estimated-rank columns, as in the simulation code.
  error <- function(estimate, target) {
    if (ncol(estimate) > ncol(target)) stop("Estimated rank exceeds the true rank.")
    tensorMiss::fle(estimate, target[, seq_len(ncol(estimate)), drop = FALSE])
  }
  losses <- lapply(1:3, function(k) {
    pre <- error(before$loadings[[k]], true_before[[k]])
    post <- error(after$loadings[[k]], true_after[[k]])
    if (k > 1L) {
      other_mode <- setdiff(2:3, k)
      pooled <- .pooled_loading(centred, cp, k, before$loadings[[1L]],
                                after$loadings[[1L]], full$initial[[other_mode]],
                                full$ranks[k])
    }
    data.frame(mode = k, true_changed = k == 1L, changed_hat = changed[k],
               id_correct = changed[k] == (k == 1L), r_full = unname(full$ranks[k]),
               r_pre = unname(before$ranks[k]), r_post = unname(after$ranks[k]),
               M1_pre = pre, M1_post = post,
               M2_pre = if (k == 1L) pre else NA_real_,
               M2_post = if (k == 1L) post else NA_real_,
               M2_pool = if (k == 1L) NA_real_ else error(pooled, true_before[[k]]),
               M3_pre = if (changed[k]) pre else error(full$loadings[[k]], true_before[[k]]),
               M3_post = if (changed[k]) post else error(full$loadings[[k]], true_after[[k]]))
  })
  result$cp_hat <- cps[1L]
  result$cp_used <- cp
  result$cp_err <- cps[1L] - truth
  result$changed_hat <- changed
  result$mode_id_correct <- changed == c(TRUE, FALSE, FALSE)
  result$ratio_Tp <- id$ratio_Tp[, 1L]
  result$r_hat_pre <- as.integer(before$ranks)
  result$r_hat_post <- as.integer(after$ranks)
  result$loss_mode <- do.call(rbind, losses)
  result
}

# Pool the unchanged mode over the full sample, using a separate
# first-mode loading matrix on either side of the estimated break.
.pooled_loading <- function(X, cp, k, before, after, other, rank) {
  p <- dim(X)[1:3]
  n_time <- dim(X)[4L]
  Z <- .unfold_series(X, k)
  B1 <- kronecker(other, before)
  B2 <- kronecker(other, after)
  S <- matrix(0, p[k], p[k])
  for (i in seq_len(n_time)) {
    Xk <- matrix(.time_slice(Z, i), nrow = p[k])
    B <- if (i <= cp) B1 else B2
    Y <- (1 / prod(p[-k])) * Xk %*% B
    S <- S + Y %*% t(Y)
  }
  .leading_vectors(S / (n_time * p[k]), rank)
}

.collect_loadings <- function(cells) {
  res_store <- lapply(cells, function(cell) {
    out_list <- cell$draws
    n_rep <- length(out_list)
    Time_i <- cell$Time
    dim_chr <- paste(cell$dim_obs, collapse = "x")
    meta_df <- do.call(rbind, lapply(seq_len(n_rep), function(sim) {
      x <- out_list[[sim]]
      valid_detect <- x$valid
      valid_idt <- valid_detect && all(x$mode_id_correct)
      data.frame(
        sim = sim,
        Time = Time_i,
        dim_obs = dim_chr,
        valid_detect = valid_detect,
        valid_idt = valid_idt,
        theta_true = x$theta_true,
        cp_hat = x$cp_hat,
        cp_used = x$cp_used,
        cp_err = x$cp_err,
        mode1_changed = x$changed_hat[1],
        mode2_changed = x$changed_hat[2],
        mode3_changed = x$changed_hat[3],
        mode1_id_correct = x$mode_id_correct[1],
        mode2_id_correct = x$mode_id_correct[2],
        mode3_id_correct = x$mode_id_correct[3],
        r1_hat = x$r_hat_full[1],
        r2_hat = x$r_hat_full[2],
        r3_hat = x$r_hat_full[3],
        r1_hat_pre = x$r_hat_pre[1],
        r2_hat_pre = x$r_hat_pre[2],
        r3_hat_pre = x$r_hat_pre[3],
        r1_hat_post = x$r_hat_post[1],
        r2_hat_post = x$r_hat_post[2],
        r3_hat_post = x$r_hat_post[3]
      )
    }))

    loss_mode_df <- do.call(rbind, lapply(seq_len(n_rep), function(sim) {
      x <- out_list[[sim]]
      if (!isTRUE(x$valid) || is.null(x$loss_mode)) return(NULL)
      cbind(
        sim = sim,
        Time = Time_i,
        dim_obs = dim_chr,
        x$loss_mode
      )
    }))

    retained <- if (nrow(meta_df) && any(meta_df$valid_idt)) {
      loss_mode_df[loss_mode_df$sim %in% meta_df$sim[meta_df$valid_idt], , drop = FALSE]
    } else NULL
    list(meta = meta_df, loss_mode = loss_mode_df, loss_mode_idt = retained,
         raw = out_list, setting = list(Time = Time_i, dim_obs = cell$dim_obs))
  })

  meta_all <- do.call(rbind, lapply(res_store, `[[`, "meta"))
  loss_mode_all <- do.call(rbind, lapply(res_store, `[[`, "loss_mode"))
  loss_mode_all_idt <- do.call(rbind, lapply(res_store, `[[`, "loss_mode_idt"))

  error_table <- do.call(rbind, lapply(res_store, function(obj) {
    meta_df <- obj$meta
    loss_mode_df <- obj$loss_mode_idt

    valid_detect_n <- sum(meta_df$valid_detect, na.rm = TRUE)
    valid_idt_n <- sum(meta_df$valid_idt, na.rm = TRUE)

    get_mean <- function(mode_k, var_nm) {
      if (!is.null(loss_mode_df) && nrow(loss_mode_df)) {
        mean(loss_mode_df[[var_nm]][loss_mode_df$mode == mode_k], na.rm = TRUE)
      } else {
        NA_real_
      }
    }

    data.frame(
      Time = unique(meta_df$Time),
      dim_obs = unique(meta_df$dim_obs),
      valid_detect = valid_detect_n,
      valid_idt = valid_idt_n,
      cp_true = unique(meta_df$theta_true),

      mode1_pre_M1  = get_mean(1, "M1_pre"),
      mode1_pre_M2  = get_mean(1, "M2_pre"),
      mode1_pre_M3  = get_mean(1, "M3_pre"),
      mode1_post_M1 = get_mean(1, "M1_post"),
      mode1_post_M2 = get_mean(1, "M2_post"),
      mode1_post_M3 = get_mean(1, "M3_post"),

      mode2_pre_M1  = get_mean(2, "M1_pre"),
      mode2_M2      = get_mean(2, "M2_pool"),
      mode2_pre_M3  = get_mean(2, "M3_pre"),
      mode2_post_M1 = get_mean(2, "M1_post"),
      mode2_post_M3 = get_mean(2, "M3_post"),

      mode3_pre_M1  = get_mean(3, "M1_pre"),
      mode3_M2      = get_mean(3, "M2_pool"),
      mode3_pre_M3  = get_mean(3, "M3_pre"),
      mode3_post_M1 = get_mean(3, "M1_post"),
      mode3_post_M3 = get_mean(3, "M3_post")
    )
  }))

  error_table <- error_table[order(error_table$Time, error_table$dim_obs), ]

  id_table <- do.call(rbind, lapply(res_store, function(obj) {
    meta_df <- obj$meta
    meta_detect <- meta_df[meta_df$valid_detect, , drop = FALSE]

    valid_detect_n <- sum(meta_df$valid_detect, na.rm = TRUE)
    valid_idt_n <- sum(meta_df$valid_idt, na.rm = TRUE)

    if (nrow(meta_detect) == 0L) {
      return(data.frame(
        Time = unique(meta_df$Time),
        dim_obs = unique(meta_df$dim_obs),
        valid_detect = valid_detect_n,
        valid_idt = valid_idt_n,
        mode1_tpr = NA_real_,
        mode2_fpr = NA_real_,
        mode3_fpr = NA_real_
      ))
    }

    data.frame(
      Time = unique(meta_df$Time),
      dim_obs = unique(meta_df$dim_obs),
      valid_detect = valid_detect_n,
      valid_idt = valid_idt_n,
      mode1_tpr = mean(meta_detect$mode1_changed, na.rm = TRUE),
      mode2_fpr = mean(meta_detect$mode2_changed, na.rm = TRUE),
      mode3_fpr = mean(meta_detect$mode3_changed, na.rm = TRUE)
    )
  }))

  id_table <- id_table[order(id_table$Time, id_table$dim_obs), ]

  list(
    error_table = error_table,
    id_table = id_table,
    meta_all = meta_all,
    loss_mode_all = loss_mode_all,
    loss_mode_all_idt = loss_mode_all_idt,
    by_setting = res_store
  )
}

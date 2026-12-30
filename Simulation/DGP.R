#' Generate one realisation of the tensor factor model in Appendix D
#'
#' @param scenario One of "S0", "S1", "S2" or "S3".
#' @param n_time Length of the series.
#' @param dimensions Vector of three mode dimensions.
#' @param dependent Use serial coefficients (0.7, 0.3) instead of (0, 0).
#' @param spacing "equal" or "unequal" for the three changes in S1 and S2.
#' @param seed Seed for this realisation. The first paper seed is 901.
#' @param correlated_noise Use the Toeplitz innovation covariance. The
#'   worked example also illustrates the independent-noise option.
#' @return X, the factor and loading histories, and the true change points.
simulate_tensor <- function(scenario = "S1", n_time = 400L,
                            dimensions = c(10, 10, 10), dependent = TRUE,
                            spacing = c("equal", "unequal"), seed = 901L,
                            correlated_noise = TRUE) {
  scenario <- match.arg(scenario, c("S0", "S1", "S2", "S3"))
  spacing <- match.arg(spacing)
  stopifnot(length(dimensions) == 3L, all(dimensions >= 3),
            all(dimensions == floor(dimensions)), length(n_time) == 1L,
            n_time == floor(n_time), n_time >= 8L)
  cps <- floor(n_time * .cp_fractions(scenario, spacing))
  set.seed(seed)
  design <- .loading_changes(scenario)
  data <- dgp_general(
    model = "tensor", dimensions = dimensions, factor_dims = c(3L, 3L, 3L),
    n_time = n_time, dependent = dependent, coeff = 0.7, true_cp = cps,
    type_mode = design$modes, type_change = rep(list("l"), length(cps)),
    transform_list = design$transforms, correlated_noise = correlated_noise
  )
  data$true_cp <- cps
  data
}

.cp_fractions <- function(scenario, spacing) {
  if (scenario == "S0") return(numeric())
  if (scenario == "S3") return(0.5)
  c(0.25, 0.5, if (spacing == "equal") 0.75 else 0.625)
}

.loading_changes <- function(scenario) {
  I <- diag(3)
  A2 <- diag(c(1, 1, 0))
  if (scenario == "S0") return(list(modes = list(), transforms = NULL))
  if (scenario == "S3")
    return(list(modes = list(1), transforms = list(list(A2, I, I))))

  # Draw A3 before A1 to retain the random sequence used for the paper.
  A3 <- matrix(rnorm(9, sd = 1 / sqrt(3)), nrow = 3)
  A3[lower.tri(A3)] <- t(A3)[lower.tri(A3)]
  A1 <- diag(c(0.5, 1, 1.5))
  A1[lower.tri(A1)] <- rnorm(3)
  if (scenario == "S1") {
    list(modes = list(1, 2, 3),
         transforms = list(list(A1, I, I), list(I, A2, I), list(I, I, A3)))
  } else {
    # Preserve the original arithmetic for the last diagonal entry.
    M2 <- diag(1 - 0.4 * (0:2))
    list(modes = list(c(1, 3), 2, c(2, 3)),
         transforms = list(list(A1, I, 3 * I), list(I, A2, I), list(I, M2, A3)))
  }
}

# General generator for user-specified vector, matrix and tensor models.
dgp_general <- function(
    model = c("vector", "matrix", "tensor"),
    dimensions,
    factor_dims,
    n_time,
    dependent = TRUE,
    coeff,
    true_cp,
    type_mode,
    type_change,
    shift_ind = NULL,
    shift_mean = NULL,
    shift_var = NULL,
    transform_list = NULL,
    add_factors = NULL,
    add_factors_coeff = NULL,
    idio = TRUE,
    correlated_noise = TRUE,
    dist = c("Gaussian", "heavy")
) {
  model <- match.arg(model)
  dist <- match.arg(dist)

  M <- switch(model, vector = 1L, matrix = 2L, tensor = 3L)

  stopifnot(length(dimensions) == M, length(factor_dims) == M)

  q_true <- length(true_cp)
  stopifnot(q_true == length(type_mode), q_true == length(type_change))

  cps <- sort(true_cp)

  if (!dependent) coeff <- 0

  # helpers
  runit_noise <- function(n, sd = 1) {
    if (dist == "Gaussian") {
      rnorm(n, sd = sd)
    } else {
      df <- 7
      rt(n, df = df) * sqrt((df - 2) / df) * sd
    }
  }

  matrixvariate_draw <- function(shape, size) {
    array(runit_noise(prod(shape) * size, sd = 1), c(shape, size))
  }

  VAR1_vec <- function(n, size, coeff) {
    stopifnot(abs(coeff) < 1)

    A <- coeff * diag(n)
    innov_sd <- sqrt(1 - coeff^2)

    ft <- runit_noise(n)
    out <- array(0, c(n, size))
    out[, 1] <- ft

    if (size >= 2L) {
      for (t in 2:size) {
        ft <- A %*% ft + innov_sd * runit_noise(n)
        out[, t] <- ft
      }
    }

    out
  }

  VAR1_idio <- function(dimensions, n_time, rho_e) {
    stopifnot(abs(rho_e) < 1)

    p_total <- prod(dimensions)
    cross <- 0.3

    Sigma_e <- cross ^ abs(outer(seq_len(p_total), seq_len(p_total), "-"))
    chol_e <- t(chol(Sigma_e))
    rm(Sigma_e)

    innov_sd <- sqrt(1 - rho_e^2)

    E_mat <- matrix(0, nrow = p_total, ncol = n_time)

    e_t <- as.numeric(chol_e %*% runit_noise(p_total))
    E_mat[, 1] <- e_t

    if (n_time >= 2L) {
      for (t in 2:n_time) {
        eps_t <- as.numeric(chol_e %*% runit_noise(p_total))
        e_t <- rho_e * e_t + innov_sd * eps_t
        E_mat[, t] <- e_t
      }
    }

    if (length(dimensions) == 1L) {
      array(E_mat, dim = c(dimensions, 1, n_time))
    } else {
      array(E_mat, dim = c(dimensions, n_time))
    }
  }

  mode_n_prod <- function(Tarr, Mmat, mode) {
    dims <- dim(Tarr)

    if (mode == 1) {
      pm <- Mmat %*% matrix(Tarr, nrow = dims[1])
      return(array(pm, c(nrow(Mmat), dims[2], dims[3])))
    }

    if (mode == 2) {
      pm <- Mmat %*% matrix(aperm(Tarr, c(2, 1, 3)), nrow = dims[2])
      tmp <- array(pm, c(nrow(Mmat), dims[1], dims[3]))
      return(aperm(tmp, c(2, 1, 3)))
    }

    if (mode == 3) {
      pm <- Mmat %*% matrix(aperm(Tarr, c(3, 1, 2)), nrow = dims[3])
      tmp <- array(pm, c(nrow(Mmat), dims[1], dims[2]))
      return(aperm(tmp, c(2, 3, 1)))
    }

    stop("mode must be 1/2/3.")
  }

  apply_shift <- function(mat, num_idx, mu, sd) {
    if (is.null(num_idx) || length(num_idx) != 2) return(mat)

    rows <- sample(nrow(mat), num_idx[1])
    cols <- sample(ncol(mat), num_idx[2])

    mat[rows, cols] <- mat[rows, cols] + rnorm(prod(num_idx), mu, sd)
    mat
  }

  # initial loadings + factors
  loadings_current <- vector("list", M)

  for (m in seq_len(M)) {
    loadings_current[[m]] <- matrix(
      runif(dimensions[m] * factor_dims[m], -1, 1),
      nrow = dimensions[m]
    )
  }

  cur_latent <- factor_dims
  final_latent <- factor_dims

  if (!is.null(add_factors)) {
    for (j in seq_len(q_true)) {
      final_latent <- final_latent + add_factors[[j]]
    }
  }

  if (M == 1) {
    Ft_full <- array(0, c(final_latent, n_time))
  } else if (M == 2) {
    Ft_full <- array(0, c(final_latent[1], final_latent[2], n_time))
  } else {
    Ft_full <- array(0, c(final_latent, n_time))
  }

  base <- VAR1_vec(prod(factor_dims), n_time, coeff)
  Ft_base <- array(base, c(factor_dims, n_time))

  if (M == 1) {
    Ft_full[1:factor_dims, ] <- Ft_base
  } else if (M == 2) {
    Ft_full[1:factor_dims[1], 1:factor_dims[2], ] <- Ft_base
  } else {
    Ft_full[1:factor_dims[1], 1:factor_dims[2], 1:factor_dims[3], ] <- Ft_base
  }

  loadings_hist <- vector("list", n_time)
  Ft_hist <- vector("list", n_time)

  if (isTRUE(correlated_noise)) {
    rho_e <- if (dependent) 1 - coeff else 0

    E <- VAR1_idio(
      dimensions = dimensions,
      n_time = n_time,
      rho_e = rho_e
    )
  } else {
    E <- switch(
      model,
      vector = array(matrixvariate_draw(c(dimensions, 1), n_time), c(dimensions, 1, n_time)),
      matrix = matrixvariate_draw(dimensions, n_time),
      tensor = matrixvariate_draw(dimensions, n_time)
    )
  }

  record_state <- function(t) {
    loadings_hist[[t]] <<- lapply(loadings_current, function(L) L)

    if (M == 1) {
      Ft_hist[[t]] <<- Ft_full[1:cur_latent, t]
    } else if (M == 2) {
      Ft_hist[[t]] <<- Ft_full[1:cur_latent[1], 1:cur_latent[2], t]
    } else {
      slice <- Ft_full[1:cur_latent[1], 1:cur_latent[2], 1:cur_latent[3], t]
      Ft_hist[[t]] <<- array(slice, dim = cur_latent)
    }
  }

  # iterate segments and apply changes
  start_t <- 1L

  for (j in seq_len(q_true + 1L)) {
    end_t <- if (j <= q_true) cps[j] else n_time

    for (t in start_t:end_t) {
      record_state(t)
    }

    if (j > q_true) break

    modes_j <- type_mode[[j]]
    ops_j <- type_change[[j]]

    # Loading shifts and transformations
    if ("l" %in% ops_j) {
      for (m in modes_j) {
        if (!is.null(shift_ind)) {
          loadings_current[[m]] <- apply_shift(
            loadings_current[[m]],
            shift_ind[[j]][[m]],
            shift_mean[j],
            sqrt(shift_var[j])
          )
        }

        if (!is.null(transform_list) && length(transform_list) >= j) {
          Tj <- transform_list[[j]]

          if (!is.null(Tj) && length(Tj) >= m) {
            Tjm <- Tj[[m]]

            if (!is.null(Tjm)) {
              Lm <- loadings_current[[m]]

              if (is.function(Tjm)) {
                Tjm <- Tjm(ncol(Lm))
              }

              Tjm <- as.matrix(Tjm)

              if (!is.numeric(Tjm)) {
                stop("Transform must be numeric.")
              }

              if (ncol(Lm) != nrow(Tjm)) {
                stop(sprintf(
                  "Transform dim mismatch at cp %d, mode %d: ncol(L)=%d, nrow(T)=%d",
                  j, m, ncol(Lm), nrow(Tjm)
                ))
              }

              loadings_current[[m]] <- Lm %*% Tjm
            }
          }
        }
      }
    }

    # Additional factors
    if ("f" %in% ops_j) {
      for (m in modes_j) {
        k <- add_factors[[j]][m]

        if (k > 0) {
          t0 <- cps[j] + 1L
          t1 <- n_time
          L <- t1 - t0 + 1L

          prod_other <- if (M == 1) 1L else prod(cur_latent[-m])
          raw <- VAR1_vec(k * prod_other, L, add_factors_coeff[[j]][m])

          for (ii in seq_len(L)) {
            idx <- t0 + ii - 1L

            if (M == 2) {
              if (m == 1) {
                arr_n <- array(raw[, ii], c(k, cur_latent[2]))
                Ft_full[
                  (cur_latent[1] + 1):(cur_latent[1] + k),
                  seq_len(cur_latent[2]),
                  idx
                ] <- arr_n
              }

              if (m == 2) {
                arr_n <- array(raw[, ii], c(cur_latent[1], k))
                Ft_full[
                  seq_len(cur_latent[1]),
                  (cur_latent[2] + 1):(cur_latent[2] + k),
                  idx
                ] <- arr_n
              }
            }

            if (M == 3) {
              sel1 <- seq_len(cur_latent[1])
              sel2 <- seq_len(cur_latent[2])
              sel3 <- seq_len(cur_latent[3])

              if (m == 1) {
                arr_n <- array(raw[, ii], c(k, cur_latent[2], cur_latent[3]))
                Ft_full[
                  (cur_latent[1] + 1):(cur_latent[1] + k),
                  sel2,
                  sel3,
                  idx
                ] <- arr_n
              }

              if (m == 2) {
                arr_n <- array(raw[, ii], c(cur_latent[1], k, cur_latent[3]))
                Ft_full[
                  sel1,
                  (cur_latent[2] + 1):(cur_latent[2] + k),
                  sel3,
                  idx
                ] <- arr_n
              }

              if (m == 3) {
                arr_n <- array(raw[, ii], c(cur_latent[1], cur_latent[2], k))
                Ft_full[
                  sel1,
                  sel2,
                  (cur_latent[3] + 1):(cur_latent[3] + k),
                  idx
                ] <- arr_n
              }
            }
          }

          loadings_current[[m]] <- cbind(
            loadings_current[[m]],
            matrix(runif(dimensions[m] * k, -2, 2), nrow = dimensions[m])
          )

          cur_latent[m] <- cur_latent[m] + k
        }
      }
    }

    start_t <- cps[j] + 1L
  }

  # observations
  if (idio) {
    X <- switch(
      model,
      vector = {
        mat <- matrix(0, dimensions, n_time)

        for (t in 1:n_time) {
          mat[, t] <- loadings_hist[[t]][[1]] %*% Ft_hist[[t]] + E[, 1, t]
        }

        mat
      },
      matrix = {
        arr <- array(0, c(dimensions, n_time))

        for (t in 1:n_time) {
          arr[, , t] <-
            loadings_hist[[t]][[1]] %*%
            Ft_hist[[t]] %*%
            t(loadings_hist[[t]][[2]]) +
            E[, , t]
        }

        arr
      },
      tensor = {
        arr <- array(0, c(dimensions, n_time))

        for (t in 1:n_time) {
          A1 <- mode_n_prod(Ft_hist[[t]], loadings_hist[[t]][[1]], 1)
          A2 <- mode_n_prod(A1, loadings_hist[[t]][[2]], 2)
          A3 <- mode_n_prod(A2, loadings_hist[[t]][[3]], 3)

          arr[, , , t] <- A3 + E[, , , t]
        }

        arr
      }
    )
  } else {
    X <- switch(
      model,
      vector = {
        mat <- matrix(0, dimensions, n_time)

        for (t in 1:n_time) {
          mat[, t] <- loadings_hist[[t]][[1]] %*% Ft_hist[[t]]
        }

        mat
      },
      matrix = {
        arr <- array(0, c(dimensions, n_time))

        for (t in 1:n_time) {
          arr[, , t] <-
            loadings_hist[[t]][[1]] %*%
            Ft_hist[[t]] %*%
            t(loadings_hist[[t]][[2]])
        }

        arr
      },
      tensor = {
        arr <- array(0, c(dimensions, n_time))

        for (t in 1:n_time) {
          A1 <- mode_n_prod(Ft_hist[[t]], loadings_hist[[t]][[1]], 1)
          A2 <- mode_n_prod(A1, loadings_hist[[t]][[2]], 2)
          A3 <- mode_n_prod(A2, loadings_hist[[t]][[3]], 3)

          arr[, , , t] <- A3
        }

        arr
      }
    )
  }

  list(
    X = X,
    Ft_hist = Ft_hist,
    loadings_hist = loadings_hist
  )
}

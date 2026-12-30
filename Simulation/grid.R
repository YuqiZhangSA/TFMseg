# Common grid and checkpoint handling for detection and loading estimation.
.run_grid <- function(times, dimensions, n_rep, design, draw, cache_dir, workers) {
  positive <- function(x) is.numeric(x) && length(x) && all(is.finite(x)) &&
    all(x > 0 & x == floor(x))
  if (!positive(times) || any(times < 8) || anyDuplicated(times) ||
      !is.list(dimensions) || !length(dimensions) ||
      !all(vapply(dimensions, function(p) positive(p) && length(p) == 3L &&
                    all(p >= 3L), logical(1))) || anyDuplicated(.dim_names(dimensions)))
    stop("Supply distinct sample sizes and a list of three-dimensional settings.")
  if (!positive(n_rep) || length(n_rep) != 1 || !positive(workers) || length(workers) != 1)
    stop("Use positive integers for n_rep and workers.")
  if (workers > 1L && .Platform$OS.type == "windows")
    stop("Set workers = 1 on Windows.")
  if (!is.null(cache_dir)) {
    files <- list.files(c("Method_funcs", "Simulation"), pattern = "[.]R$", full.names = TRUE)
    files <- files[!basename(files) %in% c("tables.R", "plots.R")]
    if (!all(c("TFMseg.R", "mode_identification.R", "grid.R", "DGP.R") %in% basename(files)))
      stop("Run from the repository root when using cache_dir.")
    pkgs <- c("RTFA", "rTensor", "tensor", "tensorMiss", "Rcpp", "RcppEigen")
    versions <- vapply(pkgs, function(p) {
      if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_
    }, character(1))
    state <- list(design = design, code = tools::md5sum(files), R = R.version.string,
                  packages = versions, rng = RNGkind(), blas = unname(extSoftVersion()["BLAS"]))
    cache_key <- paste(design$scenario, design$spacing,
                       if (design$dependent) "dep" else "ind",
                       if (design$missing) "missing" else "complete",
                       paste(design$methods, collapse = "-"), sep = "_")
    folder <- file.path(cache_dir, cache_key)
    dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    manifest <- file.path(folder, "settings.rds")
    if (file.exists(manifest)) {
      if (!identical(state, readRDS(manifest)))
        stop("Different settings, source files or software in ", folder,
             ". Use a fresh cache_dir or set it to NULL.")
    } else {
      .save_draw(state, manifest)
    }
  }
  grid <- expand.grid(Time = as.integer(times), k = seq_along(dimensions))
  lapply(seq_len(nrow(grid)), function(i) {
    n_time <- grid$Time[i]
    dims <- as.integer(dimensions[[grid$k[i]]])
    label <- paste0("T", n_time, "_", paste(dims, collapse = "x"))
    message(design$scenario, "  ", i, "/", nrow(grid), "  ", label)
    run <- function(sim) {
      if (!is.null(cache_dir)) {
        file <- file.path(folder, paste0(label, "_", sim, ".rds"))
        if (file.exists(file)) return(readRDS(file))
      }
      z <- tryCatch(draw(n_time, dims, sim, design), error = function(e) {
        stop(label, ", replication ", sim, ": ", conditionMessage(e), call. = FALSE)
      })
      if (!is.null(cache_dir)) .save_draw(z, file)
      z
    }
    ids <- seq_len(n_rep)
    if (workers == 1L) {
      draws <- lapply(ids, run)
    } else {
      draws <- parallel::mclapply(ids, run, mc.cores = workers, mc.set.seed = FALSE)
      failed <- which(vapply(draws, function(z) is.null(z) || inherits(z, "try-error"),
                              logical(1)))
      if (length(failed)) stop("Worker failed for ", label, ". ", draws[[failed[1L]]])
    }
    list(Time = n_time, dim_obs = dims, draws = draws)
  })
}

.dim_names <- function(dimensions) {
  vapply(dimensions, paste, collapse = "x", FUN.VALUE = character(1), USE.NAMES = FALSE)
}

.save_draw <- function(result, file) {
  temp <- tempfile(tmpdir = dirname(file))
  on.exit(unlink(temp))
  saveRDS(result, temp)
  if (!file.rename(temp, file)) stop("Could not save ", file)
}

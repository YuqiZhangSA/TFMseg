#' Display a simulation table in the layout used in the paper
#'
#' @param x Detection simulation.
#' @param type "detection" or "identification".
#' @param compare Independent S0 run for the right half of Tables D.1-D.4.
#' @param threshold Cutoff for the scaled mode statistic.
#' @return A formatted HTML table. The unrounded values remain available
#'   in x$summary and mode_summary(x).
paper_table <- function(x, type = c("detection", "identification"),
                        compare = NULL, threshold = 3.8) {
  type <- match.arg(type)
  null <- x$design$scenario == "S0"
  missing <- x$design$missing
  if (type == "identification") {
    z <- mode_summary(x, threshold)
    tab <- z[z$cp_index == 1L, c("Time", "dim_obs")]
    for (j in 1:3) {
      tab[[paste0("tpr", j)]] <- z$TPR[z$cp_index == j]
      tab[[paste0("fpr", j)]] <- z$FPR[z$cp_index == j]
    }
    tab$n <- z$n_valid_reps[z$cp_index == 1L]
    labels <- c("T", "Dimensions", rep(c("TPR", "FPR"), 3), "Retained")
    groups <- c(" " = 2, "j = 1" = 2, "j = 2" = 2, "j = 3" = 2, " " = 1)
  } else if (null) {
    if (is.null(compare) || !x$design$dependent || compare$design$dependent ||
        compare$design$scenario != "S0" || x$n_rep != compare$n_rep ||
        !identical(x$summary[, 1:3], compare$summary[, 1:3]))
      stop("Supply matched dependent and independent S0 results, in that order.")
    null_columns <- function(z) data.frame(z[, 8:10], .runtime_text(z))
    tab <- cbind(x$summary[, 1:3], null_columns(x$summary), null_columns(compare$summary))
    labels <- c("T", "Dimensions", "Method", rep(c("0", "1", "≥ 2", "Runtime (s)"), 2))
    groups <- c(" " = 3, "(0.7, 0.3)" = 4, "(0, 0)" = 4)
  } else {
    tab <- x$summary[, c(1:3, 6:13)]
    labels <- c("T", "Dimensions", "Method", "≤ −2", "−1", "0", "1", "≥ 2",
                "j = 1", "j = 2", "j = 3")
    groups <- c(" " = 3, "Estimated minus true count" = 5, "Accuracy" = 3)
    if (missing) {
      tab <- tab[, -3]
      labels <- labels[-3]
      groups[1L] <- 2L
    } else {
      tab$runtime <- .runtime_text(x$summary)
      labels <- c(labels, "Runtime (s)")
      groups <- c(groups, " " = 1)
    }
  }
  tab$dim_obs <- .dim_labels(tab$dim_obs)
  rates <- vapply(tab, is.numeric, logical(1)) & !names(tab) %in% c("Time", "n")
  tab[rates] <- lapply(tab[rates], .format_probability)
  knitr::kable(tab, format = "html", col.names = labels, digits = 2,
               row.names = FALSE, align = "c") |>
    kableExtra::kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                              full_width = FALSE) |>
    kableExtra::add_header_above(groups)
}

# Format once, leaving the unrounded rates in the simulation object.
# For example, 39/40 is printed as 0.97 in Tables D.37 and D.43.
.format_probability <- function(x) {
  out <- sprintf("%.2f", x)
  out[out == "0.00"] <- "0"
  out[out == "1.00"] <- "1"
  out[is.na(x)] <- NA_character_
  out
}

.runtime_text <- function(tab) {
  sprintf("%.2f ± %.2f", tab[["Mean time (s)"]], tab[["SD time (s)"]])
}

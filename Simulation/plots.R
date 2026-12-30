#' Plot a simulation result
#'
#' @param x Output of simulate_detection() or simulate_loadings().
#' @param type "histogram", "boxplot", "runtime" or "modes". The default
#'   is "boxplot" for S3 and "histogram" for the other scenarios.
#' @param compare A second simulation for complete versus incomplete data,
#'   or for comparing runtimes with and without serial dependence.
#' @param times,dimensions Sample sizes and list of dimension vectors to show.
#' @param methods Methods to display, in the desired order.
#' @param binwidth,alpha Width and opacity of the histogram bars.
#' @param layout For boxplots, use "row" for Figure 2 or "grid" for D.9.
#' @param ylim Boxplot limits, either a numeric pair or a list by dimension.
#' @param true_cps Plot mode scores at true (TRUE) or estimated (FALSE) changes.
#' @param ... Reserved for the generic plot method.
#' @return A ggplot object.
#' @examples
#' plot(out, type = "histogram", times = c(400, 1600))
#' plot(out, type = "runtime", compare = independent)
#' plot(loadings, type = "boxplot", times = 400, layout = "row")
plot.tfm_sim <- function(x, type = NULL, compare = NULL, times = NULL,
                         dimensions = NULL, methods = NULL, binwidth = 1 / 16,
                         alpha = 0.5, layout = c("grid", "row"), ylim = NULL,
                         true_cps = TRUE, ...) {
  if (length(list(...))) stop("Unknown plot option. See the arguments of plot.tfm_sim().")
  loading <- x$design$scenario == "S3"
  if (is.null(type)) type <- if (loading) "boxplot" else "histogram"
  type <- match.arg(type, c("histogram", "boxplot", "runtime", "modes"))
  if (loading != (type == "boxplot"))
    stop("Use a loading simulation for boxplots and a detection simulation otherwise.")
  data <- if (loading) x$meta_all else x$df_raw
  if (is.null(times)) times <- sort(unique(data$Time))
  dims <- if (is.null(dimensions)) unique(data$dim_obs) else .dim_names(dimensions)
  if (!all(times %in% data$Time) || !all(dims %in% data$dim_obs))
    stop("The requested times or dimensions are absent from the results.")
  if (!is.null(compare)) {
    if (!inherits(compare, "tfm_sim") || !type %in% c("runtime", "histogram") ||
        compare$design$scenario != x$design$scenario ||
        compare$design$spacing != x$design$spacing ||
        !all(times %in% compare$df_raw$Time) || !all(dims %in% compare$df_raw$dim_obs))
      stop("Use comparable results from the same scenario, spacing and grid.")
    if (type == "histogram" && (compare$design$missing == x$design$missing ||
        compare$design$dependent != x$design$dependent || x$n_rep != compare$n_rep))
      stop("Compare complete and missing data under the same design.")
    if (type == "runtime" && compare$design$dependent == x$design$dependent)
      stop("Supply one dependent and one independent run.")
  }
  if (is.null(methods)) {
    methods <- x$design$methods
    if (!is.null(compare)) methods <- intersect(methods, compare$design$methods)
    if (type == "runtime") methods <- intersect(c("TFMseg", "LR"), methods)
  }
  if (!length(methods) || !all(methods %in% x$design$methods) ||
      (!is.null(compare) && !all(methods %in% compare$design$methods)))
    stop("Requested methods are absent from the results.")
  switch(type,
    histogram = .plot_histogram(x, compare, times, dims, methods, binwidth, alpha),
    runtime = .plot_runtime(x, compare, times, dims, methods),
    boxplot = .plot_boxes(x, times, dims, match.arg(layout), ylim),
    modes = .plot_modes(x, times, dims, true_cps)
  )
}

.dim_labels <- function(dims) paste0("(", gsub("x", ",", dims), ")")

.plot_histogram <- function(x, compare, times, dims, methods, binwidth, alpha) {
  fractions <- .cp_fractions(x$design$scenario, x$design$spacing)
  side_by_side <- !is.null(compare)
  if (side_by_side && length(methods) != 1L)
    stop("Choose one method for the missingness comparison.")
  assemble <- function(obj) {
    df <- obj$cp_est_df
    df$Dataset <- "All"
    if (length(fractions)) {
      exact <- .accurate_cps(obj)
      exact$Dataset <- rep("Exact 3", nrow(exact))
      df <- rbind(df, exact)
    }
    df$panel <- if (side_by_side) {
      if (obj$design$missing) "Missingness" else "Complete data"
    } else df$method
    df
  }
  data <- assemble(x)
  if (side_by_side) data <- rbind(data, assemble(compare))
  data <- data[data$Time %in% times & data$dim_obs %in% dims & data$method %in% methods, ]
  panels <- if (side_by_side) c("Complete data", "Missingness") else methods
  data$panel <- factor(data$panel, panels)
  data$Time <- factor(data$Time, times, paste0("T=", times))
  data$dim_obs <- factor(data$dim_obs, dims, .dim_labels(dims))
  data$Dataset <- factor(data$Dataset, c("All", "Exact 3"))
  centre <- if (length(fractions)) fractions[1L] else 0.25
  g <- ggplot2::ggplot(data, ggplot2::aes(x = scaled_cp))
  detected <- data[is.finite(data$scaled_cp), , drop = FALSE]
  if (nrow(detected)) {
    # The two outer bins straddle the plotting limits. Only the interior
    # bars are displayed in the paper.
    g <- g + ggplot2::geom_histogram(ggplot2::aes(fill = Dataset), data = detected,
                                    binwidth = binwidth, center = centre, na.rm = TRUE,
                                    colour = "black", position = "identity", alpha = alpha) +
      ggplot2::scale_fill_manual(values = c("All" = "#F8766D", "Exact 3" = "#00BFC4"),
                                 drop = FALSE)
  } else {
    g <- g + ggplot2::annotate("text", x = 0.5, y = x$n_rep / 2, label = "No detections")
  }
  if (length(fractions)) {
    lines <- expand.grid(Time = times, fraction = fractions)
    window <- round(2 * log(lines$Time)) / lines$Time
    lines$position <- floor(lines$Time * lines$fraction) / lines$Time
    lines$Time <- factor(lines$Time, times, paste0("T=", times))
    bounds <- rbind(transform(lines, position = position - window),
                    transform(lines, position = position + window))
    g <- g +
      ggplot2::geom_vline(data = lines, ggplot2::aes(xintercept = position),
                          linetype = "dashed", colour = "red", linewidth = 0.6) +
      ggplot2::geom_vline(data = bounds, ggplot2::aes(xintercept = position),
                          linetype = "dotted", colour = "steelblue1", linewidth = 0.4)
  }
  g + ggplot2::facet_grid(dim_obs ~ Time + panel, drop = FALSE) +
    ggplot2::scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25)) +
    ggplot2::scale_y_continuous(limits = c(0, x$n_rep), breaks = pretty(c(0, x$n_rep)),
                                oob = scales::squish) +
    ggplot2::labs(x = paste0("Estimated change points (", x$design$scenario, ")"),
                  y = "Frequencies") +
    ggplot2::theme_bw() +
    ggplot2::theme(panel.border = ggplot2::element_blank(),
                   axis.line = ggplot2::element_line(colour = "black"),
                   panel.grid.major = ggplot2::element_line(colour = "grey90"),
                   panel.grid.minor = ggplot2::element_line(colour = "grey95"),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(face = "bold"),
                   axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 14)),
                   legend.position = if (length(fractions)) "bottom" else "none")
}

.plot_runtime <- function(x, compare, times, dims, methods) {
  panel <- function(obj) {
    tab <- obj$summary
    data.frame(Time = tab$Time, dim_obs = tab$dim_obs, method = tab$Method,
               mean = tab[["Mean time (s)"]], sd = tab[["SD time (s)"]],
               dependence = if (obj$design$dependent) "(0.7, 0.3)" else "(0, 0)")
  }
  data <- panel(x)
  if (!is.null(compare)) data <- rbind(data, panel(compare))
  data <- data[data$Time %in% times & data$dim_obs %in% dims & data$method %in% methods, ]
  data$dim_obs <- factor(data$dim_obs, dims, .dim_labels(dims))
  data$method <- factor(data$method, methods)
  data$index <- match(data$Time, times)
  data$dependence <- factor(data$dependence, c("(0.7, 0.3)", "(0, 0)"))
  g <- ggplot2::ggplot(data, ggplot2::aes(x = index, y = mean, group = method,
                                         colour = method, linetype = method, shape = method))
  if (any(is.finite(data$sd))) {
    g <- g + ggplot2::geom_ribbon(ggplot2::aes(ymin = pmax(mean - sd, 1e-8),
                                               ymax = mean + sd, fill = method),
                                  colour = NA, alpha = 0.3, show.legend = FALSE)
  }
  if (length(times) > 1L) g <- g + ggplot2::geom_line(linewidth = 0.5)
  g + ggplot2::geom_point(size = 1.5) +
    ggplot2::geom_hline(yintercept = c(1, 10, 100), linetype = "dashed",
                        colour = "grey35", linewidth = 0.35) +
    ggplot2::scale_x_continuous(breaks = seq_along(times), labels = times) +
    ggplot2::scale_y_log10() +
    ggplot2::facet_grid(dependence ~ dim_obs) +
    ggplot2::labs(x = "Time", y = "Runtime (s)", colour = NULL, shape = NULL,
                  linetype = NULL, fill = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(legend.position = "bottom", strip.background = ggplot2::element_blank(),
                   strip.text.x = ggplot2::element_text(face = "bold"),
                   axis.text.x = ggplot2::element_text(angle = 25, hjust = 1),
                   panel.grid = ggplot2::element_blank())
}

.loading_errors <- function(x) {
  d <- x$loss_mode_all_idt
  if (!nrow(x$meta_all) || is.null(d) || !nrow(d))
    stop("No S3 replications passed both detection and mode identification.")
  long <- function(z, name, value, offset) {
    data.frame(z[c("sim", "Time", "dim_obs", "mode")], estimator = name,
               error = z[[value]], position = c(1, 4, 8)[z$mode] + offset)
  }
  rbind(long(d, "pre", "M1_pre", 0), long(d, "post", "M1_post", 1),
        long(d[d$mode > 1, ], "pooled", "M2_pool", 2))
}

.plot_boxes <- function(x, times, dims, layout, ylim) {
  d <- .loading_errors(x)
  d <- d[d$Time %in% times & d$dim_obs %in% dims, ]
  if (!nrow(d)) stop("No retained replications in the selected panels.")
  d$dim_obs <- factor(d$dim_obs, dims, .dim_labels(dims))
  d$Time <- factor(d$Time, times, paste0("T = ", times))
  d$estimator <- factor(d$estimator, c("pre", "post", "pooled"),
                        c("Segment pre", "Segment post", "Mode-informed"))
  if (is.list(ylim) && (layout != "grid" || length(ylim) != length(dims)))
    stop("For grid plots supply one pair of limits per dimension vector.")
  formula <- if (layout == "row") Time ~ dim_obs else {dim_obs ~ Time}
  g <- ggplot2::ggplot(d, ggplot2::aes(x = position, y = error, fill = estimator,
                                       group = position)) +
    ggplot2::geom_vline(xintercept = c(3, 7), linetype = "dashed",
                        colour = "grey50", linewidth = 0.4) +
    ggplot2::geom_boxplot(width = 0.65, outlier.size = 1.2, outlier.alpha = 0.75) +
    ggplot2::scale_x_continuous(breaks = c(1.5, 5, 9), labels = paste("Mode", 1:3)) +
    ggplot2::scale_fill_manual(values = c("#F4B6C2", "#D97A9A", "#A1D99B"), drop = FALSE) +
    ggplot2::labs(x = NULL, y = "Loading estimation error", fill = NULL) +
    ggplot2::facet_grid(formula, scales = if (is.list(ylim)) "free_y" else "fixed",
                        drop = FALSE) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(axis.title.y = ggplot2::element_text(size = 12),
                   axis.text = ggplot2::element_text(size = 10),
                   axis.ticks.x = ggplot2::element_blank(),
                   strip.background = ggplot2::element_blank(),
                   strip.text = ggplot2::element_text(size = 10, face = "bold"),
                   legend.position = "bottom", panel.grid.minor = ggplot2::element_blank())
  if (is.list(ylim)) {
    scales <- lapply(ylim, function(lim) ggplot2::scale_y_continuous(limits = lim))
    g <- g + ggh4x::facetted_pos_scales(y = scales)
  } else if (!is.null(ylim)) {
    g <- g + ggplot2::coord_cartesian(ylim = ylim)
  }
  g
}

.plot_modes <- function(x, times, dims, true_cps) {
  d <- if (true_cps) x$true_scores else x$mode_scores
  d <- d[d$Time %in% times & d$dim_obs %in% dims & is.finite(d$ratio_Tp), ]
  if (!nrow(d)) stop("No mode scores for these settings.")
  truth <- .identifiable_modes(x$design$scenario)
  d$changed <- mapply(function(j, k) k %in% truth[[j]], d$cp_index, d$mode)
  d$dim_obs <- factor(d$dim_obs, dims, .dim_labels(dims))
  d$Time <- factor(d$Time, times, paste0("T = ", times))
  d <- d[order(d$Time, d$dim_obs, d$cp_index, d$sim, d$mode), ]
  d$index <- seq_len(nrow(d))
  bound <- unname(quantile(d$ratio_Tp[!d$changed], 0.99))
  ggplot2::ggplot(d, ggplot2::aes(index, ratio_Tp, colour = changed)) +
    ggplot2::geom_point(alpha = 0.55, size = 1) +
    ggplot2::geom_hline(yintercept = bound, linetype = 2) +
    ggplot2::facet_grid(. ~ Time + dim_obs, scales = "free_x") +
    ggplot2::scale_colour_discrete(labels = c("Unchanged", "Changed")) +
    ggplot2::labs(x = NULL, y = "Scaled mode statistic", colour = NULL,
                  caption = sprintf("Pooled 0.99 quantile for unchanged modes = %.3f", bound)) +
    ggplot2::theme_classic() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(),
                   axis.ticks.x = ggplot2::element_blank(), legend.position = "bottom")
}

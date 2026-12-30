library(ggplot2)

#' Plot the real-data results
#'
#' @param x Output of analyse_taxi() or analyse_portfolios().
#' @param type "ranks" for Figures 4, 5 and E.1, or "heatmap" for Figure 1.
#' @param compare Equal-weighted portfolio results for the right panel of Figure 1.
#' @param threshold Cutoff for the scaled mode statistics.
#' @param ... Reserved for plot().
#' @return A ggplot object.
plot.tfm_real <- function(x, type = c("ranks", "heatmap"), compare = NULL,
                          threshold = 3.8, ...) {
  type <- match.arg(type)
  if (type == "ranks") return(.rank_plot(x, threshold))
  if (!"mode3" %in% names(x$changes) || !inherits(compare, "tfm_real") ||
      "mode3" %in% names(compare$changes))
    stop("For Figure 1 use plot(taxi, type = 'heatmap', compare = equal).")
  .heatmap_pair(x, compare, threshold)
}

# In each row the symbols refer to the modes in order, from top to bottom.
.rank_plot <- function(x, threshold) {
  taxi <- "mode3" %in% names(x$changes)
  ranks <- x$ranks
  n <- length(ranks)
  colours <- if (taxi) {
    hcl(h = 15 + (0:(n - 1)) * 360 / n, c = 90, l = 55)
  } else scales::hue_pal()(n)
  names(colours) <- ranks
  labels <- sprintf("<span style='color:%s'>(%s)</span>", colours, gsub("-", ",", ranks))
  d <- x$changes
  d$row <- match(d$rank, rev(ranks))
  if (taxi) {
    offsets <- c(0.30, 0, -0.35)
    modes <- c("pick-up", "drop-off", "hrs")
    y_title <- expression((r[1] * "," ~ r[2] * "," ~ r[3]))
    x_title <- "Date (business days)"
    x_scale <- scale_x_date(limits = range(x$dates), date_breaks = "6 months",
                            date_labels = "%Y-%m", expand = c(0, 0))
  } else {
    offsets <- c(0.15, -0.15)
    modes <- c("Market equity", "Book-to-equity ratio")
    y_title <- expression((r[1] * "," ~ r[2]))
    x_title <- "Date (monthly)"
    last <- seq(max(x$dates), by = "month", length.out = 2)[2] - 1
    ticks <- c(seq(min(x$dates), last, by = "3 years"), last)
    x_scale <- scale_x_date(limits = c(min(x$dates), last), breaks = ticks,
                            date_labels = "%Y", expand = c(0, 0))
  }
  symbols <- do.call(rbind, lapply(seq_along(modes), function(k) {
    data.frame(rank = d$rank, date = d$date, y = d$row + offsets[k],
               mode = factor(k, levels = seq_along(modes)), score = d[[paste0("mode", k)]])
  }))
  lr <- data.frame(date = do.call(c, unname(x$lr)), row = rep(n:1, lengths(x$lr)))
  # Figure 4 offsets the LR diamonds by seven days for visibility.
  # The dates returned by the analysis retain their original values.
  if (taxi) lr$date <- lr$date + 7L
  ten_colour <- if (taxi) "#9c5bcc" else "purple"
  point_size <- if (taxi) 3.3 else 3.7
  label_size <- if (taxi) 13 else 12

  p <- ggplot() +
    geom_vline(xintercept = as.numeric(x$tenseg), colour = ten_colour,
               linetype = "dotted", linewidth = if (taxi) 0.8 else 0.7,
               alpha = if (taxi) 0.85 else 1)
  if (taxi) {
    p <- p + geom_segment(data = d, aes(x = date, xend = date, y = row - 0.32,
                                       yend = row + 0.32, colour = rank), linewidth = 0.65)
  }
  p <- p +
    geom_point(data = symbols, aes(date, y, shape = mode), colour = "grey75",
               size = point_size) +
    geom_point(data = symbols[symbols$score > threshold, ],
               aes(date, y, shape = mode, colour = rank), show.legend = FALSE,
               size = if (taxi) 3.8 else point_size) +
    geom_point(data = lr, aes(date, row), shape = 18, size = 4.1, alpha = 0.85) +
    scale_colour_manual(values = colours, guide = "none") +
    scale_shape_manual(values = c(16, 15, 17)[seq_along(modes)],
                       labels = sprintf("TFMseg: Mode %d (%s)", seq_along(modes), modes)) +
    scale_y_continuous(breaks = n:1, labels = labels) + x_scale +
    labs(x = x_title, y = y_title)

  key <- data.frame(method = c("TenSeg", "LR"), date = min(x$dates), y = 1)
  p +
    geom_segment(data = key[1, ], aes(x = date, xend = date, y = y, yend = y,
                                     alpha = method), show.legend = c(alpha = TRUE, shape = FALSE)) +
    geom_point(data = key[2, ], aes(date, y, alpha = method), show.legend = c(alpha = TRUE, shape = FALSE)) +
    scale_alpha_manual(values = c(TenSeg = 0, LR = 0), breaks = key$method,
                       labels = c("TenSeg", if (nrow(lr)) "LR" else "LR (no detected change)")) +
    guides(shape = guide_legend(order = 1, nrow = 1,
                                override.aes = list(colour = "grey55", size = 5)),
           alpha = guide_legend(order = 2, nrow = 1, keywidth = grid::unit(1.3, "cm"),
                                override.aes = list(alpha = 1, colour = c(ten_colour, "black"),
                                  linetype = c("dotted", "blank"), linewidth = c(1, 0),
                                  shape = c(NA, if (nrow(lr)) 18 else NA), size = c(NA, 5)))) +
    theme_classic(base_size = if (taxi) 14 else 12) +
    theme(panel.grid.major.y = element_line(colour = "grey85", linewidth = 0.3,
                                            linetype = "dashed"),
          axis.text.x = element_text(size = label_size, angle = 30, hjust = 1, colour = "black"),
          axis.text.y = ggtext::element_markdown(size = label_size),
          legend.position = "bottom", legend.box = "vertical",
          legend.margin = margin(0, 0, 0, 0), legend.spacing.y = grid::unit(4, "pt"),
          legend.title = element_blank(), legend.text = element_text(size = if (taxi) 16 else 12))
}

.heatmap_pair <- function(taxi, equal, threshold) {
  left <- subset(taxi$changes, rank == "4-2-2")
  right <- subset(equal$changes, rank == "2-2")
  scores <- function(d) as.matrix(d[grep("^mode", names(d))])
  limits <- range(scores(left), scores(right))
  panel <- function(d, title, labels, date_format) {
    values <- scores(d)
    cells <- expand.grid(x = seq_len(nrow(values)), k = seq_len(ncol(values)))
    cells$score <- as.vector(values)
    cells$y <- length(labels) + 1 - cells$k

    marked <- cells[cells$score > threshold, ]
    h <- merge(marked, data.frame(offset = seq(-0.72, 0.72, by = 0.18)))
    h$x1 <- h$x - 0.46 + pmax(-h$offset, 0)
    h$x2 <- h$x + 0.46 - pmax(h$offset, 0)
    h$y1 <- h$y - 0.46 + pmax(h$offset, 0)
    h$y2 <- h$y + 0.46 - pmax(-h$offset, 0)

    ggplot(cells, aes(x, y)) +
      geom_tile(aes(fill = score), colour = "white", linewidth = 0.8) +
      geom_segment(data = h, aes(x = x1, xend = x2, y = y1, yend = y2),
                   colour = "white", linetype = "dashed", linewidth = 0.45, alpha = 0.75) +
      geom_text(aes(label = sprintf("%.3f", score)), size = 5.2) +
      scale_x_continuous(breaks = seq_len(nrow(d)), labels = format(d$date, date_format),
                         expand = c(0, 0)) +
      scale_y_continuous(breaks = seq_along(labels), labels = rev(labels), expand = c(0, 0)) +
      scale_fill_gradientn(colours = c("#F7F7F7", "#C6DBEF", "#6BAED6", "#08519C", "#08306B"),
                           limits = limits, breaks = c(limits[1], threshold, limits[2]),
                           labels = function(z) sprintf("%.3f", z),
                           name = expression(frac("‖" * widehat(Xi) * "‖", 1/sqrt(T) + 1/p))) +
      labs(x = NULL, y = NULL, title = title) +
      theme_minimal(base_size = 20) +
      theme(panel.grid = element_blank(), plot.title = element_text(size = 16, hjust = 0.5),
            axis.text.x = element_text(size = 13),
            axis.text.y = element_text(size = 14, angle = 90, hjust = 0.5, vjust = 0.5),
            legend.title = element_text(size = 14), legend.text = element_text(size = 13))
  }

  panels <- patchwork::wrap_plots(
    panel(left, "NYC Yellow Taxi", c("Pick-up", "Drop-off", "Hour"), "%Y-%m-%d"),
    panel(right, "Fama-French", c("Market equity", "Book-to-equity ratio"), "%Y-%m"),
    nrow = 1, widths = c(1.1, 1), guides = "collect"
  )
  cowplot::ggdraw() +
    cowplot::draw_plot(panels, x = 0.045, y = 0.09, width = 0.95, height = 0.88) +
    cowplot::draw_label("Estimated change points", x = 0.5, y = 0.025, size = 16) +
    cowplot::draw_label("Mode", x = 0.014, y = 0.52, angle = 90, size = 16)
}

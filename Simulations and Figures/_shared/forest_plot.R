source("../../_shared/interval_metrics.R", local = TRUE)

compute_two_facet_long <- function(estimates, ses, labels, m, alpha = 0.05,
                                   direction = "positive", r = 1.3,
                                   ct = qnorm(1 - alpha / (2 * m)), k = NULL) {
  z <- estimates / ses
  if (is.null(k)) k <- sum(abs(z) > ct)
  stopifnot(length(estimates) == length(ses), length(labels) == length(z),
            length(direction) %in% c(1, length(z)), all(ses > 0),
            all(direction %in% c("positive", "negative")), k <= m,
            k >= sum(abs(z) > ct), k > 0)
  idx <- which(abs(z) > ct)
  negative <- rep_len(direction, length(z))[idx] == "negative"
  make_rows <- function(method, conditional) {
    level <- if (conditional) alpha else alpha * k / m
    reflect <- method == "DP+" & negative
    ci <- interval_batch(ifelse(reflect, -z[idx], z[idx]), level, method,
                         if (conditional) ct, r)
    ci[reflect, ] <- with(ci[reflect, ], data.frame(
      lower = -upper, upper = -lower, lower_closed = upper_closed,
      upper_closed = lower_closed))
    signs <- interval_scores(ci, rep(1, length(idx)))
    data.frame(label = labels[idx], mean_z = z[idx], se = ses[idx], k, m, ct, level,
               setting = if (conditional) "Conditional CIs" else "BY Adjusted CIs",
               family = ifelse(reflect, "DP-", method), ci,
               weak_positive = signs$weak, strict_positive = signs$strict,
               excludes_zero = interval_scores(ci, 0)$miss)
  }
  both <- function(method) rbind(make_rows(method, FALSE), make_rows(method, TRUE))
  do.call(rbind, lapply(c("Standard", "MP", "DP+"), both))
}

open_marks <- function(side, dodge) {
  ggplot2::geom_point(ggplot2::aes(x = .data[[side]], group = family),
                      position = dodge, na.rm = TRUE, show.legend = FALSE,
                      shape = 21, fill = "white", size = 2, stroke = 0.8)
}

#' Render the two-facet forest plot.
#'
#' @param df Long-format data with columns from compute_two_facet_long().
#'   Caller is expected to have transformed lower/upper/mean_z to the desired
#'   x-axis scale and stored as columns `x`, `xmin`, `xmax`.
#' @param dp_label "DP+" or "DP-".
#' @param ref_line x-coord of the dashed reference line.
#' @param x_label x-axis label.
#' @param x_trans optional ggplot2 scale transform name (e.g. "log").
#' @param x_breaks optional numeric breaks for the x-axis.
forest_two_facet <- function(df, dp_label,
                              ref_line = NULL,
                              x_label = "Estimate",
                              x_trans = NULL,
                              x_breaks = ggplot2::waiver()) {
  family_levels <- c("Standard", "MP", dp_label)
  family_colors <- c(Standard = "#d7191c", MP = "#218457")
  family_colors[[dp_label]] <- "#2b83ba"

  df$family  <- factor(df$family,  levels = family_levels)
  df$setting <- factor(df$setting,
                        levels = c("BY Adjusted CIs", "Conditional CIs"),
                        ordered = TRUE)
  levels(df$setting) <- c("A    BY adjusted", "B    Conditional")
  stopifnot(!anyNA(df$family), all(is.finite(df$xmin)), all(is.finite(df$xmax)))
  df$open_left <- ifelse(df$lower_closed, NA_real_, df$xmin)
  df$open_right <- ifelse(df$upper_closed, NA_real_, df$xmax)
  dodge <- ggplot2::position_dodge(width = 0.7, orientation = "y")

  draw_forest(df, family_colors, family_levels, dodge, ref_line, x_label, x_trans, x_breaks)
}

draw_forest <- function(df, family_colors, family_levels, dodge, ref_line, x_label,
                        x_trans, x_breaks) {
  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = label, color = family)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = xmin, xmax = xmax),
                            position = dodge,
                            linewidth = 0.7, width = 0.4, orientation = "y") +
    ggplot2::geom_point(position = dodge,
                         mapping = ggplot2::aes(shape = family), size = 2.2) +
    ggplot2::scale_shape_manual(name = "Method", values = c(15, 17, 18)) +
    open_marks("open_left", dodge) + open_marks("open_right", dodge) +
    ggplot2::facet_grid(. ~ setting) +
    ggplot2::scale_color_manual(name = "Method", values = family_colors,
                                  breaks = family_levels) +
    ggplot2::labs(x = x_label, y = "") +
    theme_paper() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                    legend.position  = "bottom")

  if (!is.null(ref_line)) {
    p <- p + ggplot2::geom_vline(xintercept = ref_line,
                                  linetype = "dashed", color = "gray50",
                                  linewidth = 0.5)
  }
  if (!is.null(x_trans)) {
    p <- p + ggplot2::scale_x_continuous(trans = x_trans, breaks = x_breaks)
  } else if (!inherits(x_breaks, "waiver")) {
    p <- p + ggplot2::scale_x_continuous(breaks = x_breaks)
  }
  p
}

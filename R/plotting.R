#' @title Plotting Functions for DirectedCI
#' @description Visualization utilities for acceptance regions and confidence intervals.

utils::globalVariables(c("lower", "upper"))

#' Plot Conditional Acceptance Region
#'
#' Creates a plot showing the acceptance region envelope as a function of theta.
#'
#' @param ct Numeric > 0. Critical value.
#' @param r Numeric >= 1. Inflation factor for direction-preferring AR. Default 1.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param theta_min Numeric. Minimum theta for plot. Default -3.
#' @param theta_max Numeric. Maximum theta for plot. Default 3.
#' @param n_theta Integer. Number of theta values. Default 400.
#' @param type Character. Type of AR to plot: "dp" (direction preferring),
#'   "mp" (modified pratt), or "shortest". Default "dp".
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \dontrun{
#' plot_conditional_ar(ct = qnorm(0.975), r = 1.3, type = "dp")
#' }
#'
#' @export
plot_conditional_ar <- function(ct,
                                 r = 1,
                                 alpha = 0.05,
                                 theta_min = -3,
                                 theta_max = 3,
                                 n_theta = 400,
                                 type = c("dp", "mp", "shortest")) {
  require_ggplot2()
  type <- match.arg(type)
  validate_ct(ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  data <- conditional_ar_plot_data(ct, r, alpha, theta_min, theta_max,
                                   n_theta, type)
  build_conditional_ar_plot(data, ct, r, type)
}

require_ggplot2 <- function() {
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required for plotting.")
  }
}

conditional_ar_for_plot <- function(theta, ct, r, alpha, type) {
  switch(type,
    dp = dp_conditional_ar(theta, ct, r, alpha)$ar,
    mp = mp_conditional_ar(theta, ct, r, alpha)$ar,
    shortest = shortest_conditional_ar(theta, ct, alpha)$ar)
}

ar_range <- function(ar) {
  if (all(is.na(ar))) return(c(NA_real_, NA_real_))
  range(ar, na.rm = TRUE)
}

conditional_ar_plot_data <- function(ct, r, alpha, theta_min, theta_max,
                                     n_theta, type) {
  theta <- seq(theta_min, theta_max, length.out = n_theta)
  selected <- t(vapply(theta, function(value) {
    ar_range(conditional_ar_for_plot(value, ct, r, alpha, type))
  }, numeric(2)))
  shortest <- t(vapply(theta, function(value) {
    ar_range(shortest_conditional_ar(value, ct, alpha)$ar)
  }, numeric(2)))
  data.frame(theta, ar_min = selected[, 1], ar_max = selected[, 2],
             sar_min = shortest[, 1], sar_max = shortest[, 2])
}

build_conditional_ar_plot <- function(data, ct, r, type) {
  labels <- c(dp = "Direction Preferring", mp = "Modified Pratt",
              shortest = "Shortest")
  plot <- ggplot2::ggplot(data, ggplot2::aes(x = theta)) +
    ggplot2::geom_line(ggplot2::aes(y = ar_min), color = "blue", linewidth = 1,
                       na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = ar_max), color = "blue", linewidth = 1,
                       na.rm = TRUE)
  if (type != "shortest") plot <- add_shortest_ar_layer(plot)
  plot + ggplot2::geom_hline(yintercept = c(-ct, ct), linetype = "dashed",
    color = "grey40") + ggplot2::labs(x = expression(theta),
    y = "Acceptance region", title = paste0(labels[type], " Conditional AR (r = ", r, ")"),
    caption = if (type == "shortest") NULL else "Blue: selected AR, Red dashed: shortest AR") +
    ggplot2::theme_bw()
}

add_shortest_ar_layer <- function(plot) {
  plot + ggplot2::geom_line(ggplot2::aes(y = sar_min), color = "red",
    linewidth = 0.8, linetype = "dashed", na.rm = TRUE) +
    ggplot2::geom_line(ggplot2::aes(y = sar_max), color = "red",
      linewidth = 0.8, linetype = "dashed", na.rm = TRUE)
}

#' Compare Multiple CI Methods - Forest Plot
#'
#' Creates a forest plot comparing multiple confidence interval methods for
#' selected parameters, similar to Figures 3, 4, and 11 in the paper.
#'
#' @param estimates Numeric vector. Point estimates for each parameter.
#' @param se Numeric vector. Standard errors for each parameter.
#' @param names Character vector. Names/labels for each parameter (optional).
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param m Integer. Total number of parameters tested (for BY adjustment). Default length(estimates).
#' @param R Integer. Total number of selected parameters for BY adjustment. Default length(estimates).
#'   Use this when plotting a subset of selected endpoints but BY adjustment should use total selected count.
#' @param r Numeric >= 1. Inflation factor for DP and MP methods. Default 1.3.
#' @param ct Numeric > 0. Selection threshold on Z-scale. Default qnorm(0.975).
#' @param methods Character vector. Which CI methods to include. Options:
#'   "standard" (unadjusted), "bonferroni", "by_standard", "by_dp", "by_mp",
#'   "cond_standard", "cond_dp", "cond_mp". Default includes all.
#' @param null_value Numeric. Value representing no effect. Default 0.
#' @param direction Character. Preferred direction: "positive" or "negative". Default "positive".
#' @param show_facets Logical. If TRUE, split by BY-adjusted vs Conditional. Default TRUE.
#' @param title Character. Plot title. Default NULL (auto-generated).
#' @param xlab Character. X-axis label. Default "Effect Size".
#' @param color_palette Named character vector. Custom colors for each method. Default NULL.
#'
#' @return A ggplot2 object.
#'
#' @details
#' This function computes confidence intervals using multiple methods and
#' displays them in a forest plot format. Methods include:
#' \itemize{
#'   \item Standard (unadjusted): symmetric marginal CI at level alpha
#'   \item Bonferroni: symmetric marginal CI at level alpha/m
#'   \item BY-adjusted standard: symmetric marginal CI at level (R/m)*alpha where R is number selected
#'   \item BY-adjusted DP+: direction-preferring marginal CI at adjusted level
#'   \item BY-adjusted MP: modified Pratt marginal CI at adjusted level
#'   \item Conditional standard: shortest conditional CI at level alpha
#'   \item Conditional DP+: direction-preferring conditional CI at level alpha
#'   \item Conditional MP: modified Pratt conditional CI at level alpha
#' }
#'
#' @examples
#' \dontrun{
#' # Example with simulated data
#' set.seed(123)
#' n <- 10
#' estimates <- rnorm(n, mean = 0.5, sd = 1)
#' se <- rep(0.3, n)
#'
#' # Select significant ones
#' z_stats <- estimates / se
#' selected <- abs(z_stats) > qnorm(0.975)
#'
#' plot_ci_comparison(
#'   estimates = estimates[selected],
#'   se = se[selected],
#'   m = n
#' )
#' }
#'
#' @export
plot_ci_comparison <- function(estimates,
                               se,
                               names = NULL,
                               alpha = 0.05,
                               m = length(estimates),
                               R = length(estimates),
                               r = 1.3,
                               ct = qnorm(0.975),
                               methods = c("standard", "by_standard", "by_dp",
                                           "cond_standard", "cond_dp"),
                               null_value = 0,
                               direction = c("positive", "negative"),
                               show_facets = TRUE,
                               title = NULL,
                               xlab = "Effect Size",
                               color_palette = NULL) {
  require_ggplot2()
  direction <- match.arg(direction)
  plot_names <- if (is.null(names)) paste0("Param ", seq_along(estimates)) else names
  z_stats <- estimates / se
  if (any(abs(z_stats) <= ct)) {
    warning("Some estimates are not significant (|z| <= ct). Conditional CIs may not be valid for these.")
  }
  config <- list(alpha = alpha, m = m, selected = R, r = r, ct = ct,
    direction = direction, estimates = estimates, standard_errors = se,
    names = plot_names)
  plot_df <- ci_comparison_data(methods, z_stats, config)
  plot_df <- label_ci_comparison_data(plot_df, methods, config, show_facets)
  palette <- if (is.null(color_palette)) default_ci_palette() else color_palette
  build_ci_comparison_plot(plot_df, palette, null_value, title, xlab, show_facets)
}

ci_comparison_data <- function(methods, z_stats, config) {
  rows <- lapply(methods, function(method) {
    bounds <- t(vapply(seq_along(z_stats), function(i) {
      ci_plot_bounds(method, z_stats[i], config$standard_errors[i], config)
    }, numeric(2)))
    data.frame(name = config$names, estimate = config$estimates,
      lower = bounds[, 1], upper = bounds[, 2], method,
      stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

ci_plot_bounds <- function(method, z, scale, config) {
  with(config, {
    by_alpha <- (selected / m) * alpha
    interval <- switch(method,
      standard = shortest_marginal_ci(z, alpha),
      bonferroni = shortest_marginal_ci(z, alpha / m),
      by_standard = shortest_marginal_ci(z, by_alpha),
      by_dp = if (direction == "positive") {
        dp_marginal_ci(z, r, alpha = by_alpha)
      } else {
        dn_marginal_ci(z, r, alpha = by_alpha)
      },
      by_mp = mp_marginal_ci(z, r, by_alpha),
      cond_standard = conditional_plot_interval(
        function() shortest_conditional_ci(z, ct, alpha)),
      cond_dp = conditional_plot_interval(function() {
        if (direction == "positive") dp_conditional_ci(z, ct, r, alpha)
        else dn_conditional_ci(z, ct, r, alpha)
      }),
      cond_mp = conditional_plot_interval(
        function() mp_conditional_ci(z, ct, r, alpha)),
      stop(paste("Unknown method:", method))
    )
    interval * scale
  })
}

conditional_plot_interval <- function(compute) {
  tryCatch(compute(), error = function(e) c(NA_real_, NA_real_))
}

ci_method_labels <- function(direction) {
  dp_label <- if (direction == "positive") "DP+" else "DP-"
  c(standard = "Unadjusted", bonferroni = "Bonferroni",
    by_standard = "Standard", by_dp = dp_label, by_mp = "MP",
    cond_standard = "Standard", cond_dp = dp_label, cond_mp = "MP")
}

label_ci_comparison_data <- function(data, methods, config, show_facets) {
  labels <- ci_method_labels(config$direction)
  data$method_label <- factor(labels[data$method],
    levels = unique(labels[methods]))
  if (show_facets) {
    conditional <- data$method %in% c("cond_standard", "cond_dp", "cond_mp")
    data$setting <- ifelse(conditional, "Conditional CIs", "BY Adjusted CIs")
    data$setting <- factor(data$setting,
      levels = c("BY Adjusted CIs", "Conditional CIs"))
  }
  order <- config$names[order(config$estimates)]
  data$name <- factor(data$name, levels = order)
  data
}

default_ci_palette <- function() {
  stats::setNames(c("#d7191c", "#fdae61", "#A9A9A9", "#2b83ba", "#2b83ba", "#abdda4"),
    c("Unadjusted", "Standard", "Bonferroni", "DP+", "DP-", "MP"))
}

build_ci_comparison_plot <- function(data, palette, null_value, title, xlab,
                                     show_facets) {
  plot <- ggplot2::ggplot(data,
    ggplot2::aes(x = name, y = estimate, color = method_label)) +
    ggplot2::geom_hline(yintercept = null_value, linetype = "dashed",
      color = "grey50", linewidth = 0.5) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lower, ymax = upper),
      position = ggplot2::position_dodge(width = 0.7),
      linewidth = 0.8, width = 0.3) +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.7),
      size = 2, shape = 15) +
    ggplot2::scale_color_manual(values = palette, name = "") +
    ggplot2::labs(x = "Parameter", y = xlab,
      title = if (is.null(title)) "Confidence Interval Comparison" else title) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(legend.position = "bottom",
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid.minor = ggplot2::element_blank()) +
    ggplot2::coord_flip()
  if (show_facets && length(unique(data$setting)) > 1) {
    plot <- plot + ggplot2::facet_wrap(~ setting, scales = "free_x")
  }
  plot
}

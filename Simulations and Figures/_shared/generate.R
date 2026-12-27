## Small helpers for batching CI / AR computations.
## Sourced by explanatory and simulation figures.

#' Apply an AR (acceptance-region) function across a vector of mu values.
#' Returns a tidy data frame with columns thetas, lower, upper, type.
generate_ar <- function(mus, type = "none", ar_func, ...) {
  ars <- t(vapply(mus, function(mu) ar_func(mu, ...), numeric(2)))
  data.frame(
    thetas = mus,
    lower  = ars[, 1],
    upper  = ars[, 2],
    type   = rep(type, nrow(ars)),
    stringsAsFactors = FALSE
  )
}

#' Apply a CI function across a vector of y values.
#' Returns a tidy data frame with columns y, lower, upper, type.
generate_ci <- function(ys, type = "none", ci_func, ...) {
  evaluate <- function(y) {
    bounds <- ci_func(y, ...)
    stopifnot(length(bounds) == 2, all(is.finite(bounds)), bounds[1] <= bounds[2])
    bounds
  }
  slow <- exists("FIGURE_MODE", inherits = TRUE) &&
    identical(get("FIGURE_MODE", inherits = TRUE), "slow")
  cores <- suppressWarnings(as.integer(Sys.getenv("DIRECTEDCI_CORES", "8")))
  if (is.na(cores) || cores < 1) cores <- 1L
  results <- if (slow && cores > 1 && .Platform$OS.type != "windows") {
    parallel::mclapply(ys, evaluate, mc.cores = cores, mc.preschedule = TRUE)
  } else {
    lapply(ys, evaluate)
  }
  if (!all(vapply(results, is.numeric, logical(1)))) stop("Interval generation failed")
  cis <- do.call(rbind, results)
  data.frame(
    y     = ys,
    lower = cis[, 1],
    upper = cis[, 2],
    type  = rep(type, nrow(cis)),
    stringsAsFactors = FALSE
  )
}

#' Combine two ggplots side-by-side with a shared bottom legend.
combine_plots <- function(p1, p2, labels = c("A", "B"),
                           rel_widths = c(1, 1),
                           rel_heights_legend = c(1, 0.08)) {
  legend <- tryCatch(
    cowplot::get_legend(p2 + ggplot2::theme(legend.position = "bottom")),
    error = function(e) NULL
  )
  title_theme <- ggplot2::theme(
    legend.position = "none",
    plot.title      = ggplot2::element_text(size = 16, face = "bold", hjust = 0.5,
                                              margin = ggplot2::margin(b = 14)),
    plot.margin     = ggplot2::margin(t = 16, r = 8, b = 4, l = 8)
  )
  p1_noleg <- p1 + ggplot2::ggtitle(labels[1]) + title_theme
  p2_noleg <- p2 + ggplot2::ggtitle(labels[2]) + title_theme

  plots_row <- cowplot::plot_grid(
    p1_noleg, p2_noleg,
    nrow = 1, align = "h", rel_widths = rel_widths
  )
  if (!is.null(legend)) {
    cowplot::plot_grid(plots_row, legend, ncol = 1,
                       rel_heights = rel_heights_legend)
  } else {
    plots_row
  }
}

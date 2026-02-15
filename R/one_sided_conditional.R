#' @title One-Sided Conditional Confidence Intervals
#' @description Functions for one-sided truncated normal density and
#'   shortest one-sided conditional CI computation.

#' PDF of one-sided truncated normal
#'
#' Density of a normal distribution truncated to (ct, Inf).
#'
#' @param y Numeric vector. Points at which to evaluate density.
#' @param mu Numeric. Mean of underlying normal.
#' @param sigma Numeric. Standard deviation. Default 1.
#' @param ct Numeric. Truncation threshold (lower).
#'
#' @return Numeric vector of density values.
#' @keywords internal
pdf_one_sided_tn <- function(y, mu, sigma = 1, ct) {
  # Probability of being above threshold
  p_above <- 1 - pnorm((ct - mu) / sigma)
  # Density is normal density divided by selection probability, zero below ct
  d <- dnorm((y - mu) / sigma) / sigma / p_above
  d[y <= ct] <- 0
  d
}

#' CDF of one-sided truncated normal
#'
#' @param y Numeric. Point at which to evaluate CDF.
#' @param mu Numeric. Mean of underlying normal.
#' @param sigma Numeric. Standard deviation. Default 1.
#' @param ct Numeric. Truncation threshold (lower).
#'
#' @return Numeric. CDF value.
#' @keywords internal
cdf_one_sided_tn <- function(y, mu, sigma = 1, ct) {
  if (y <= ct) return(0)
  p_above <- 1 - pnorm((ct - mu) / sigma)
  (pnorm((y - mu) / sigma) - pnorm((ct - mu) / sigma)) / p_above
}

#' Quantile of one-sided truncated normal
#'
#' @param p Numeric. Probability.
#' @param mu Numeric. Mean.
#' @param sigma Numeric. Standard deviation. Default 1.
#' @param ct Numeric. Truncation threshold.
#'
#' @return Numeric. Quantile value.
#' @keywords internal
quantile_one_sided_tn <- function(p, mu, sigma = 1, ct) {
  p_above <- 1 - pnorm((ct - mu) / sigma)
  qnorm(pnorm((ct - mu) / sigma) + p * p_above) * sigma + mu
}

#' Shortest one-sided conditional CI
#'
#' Computes the shortest CI for a normal mean conditional on Y > ct.
#' This is the one-sided selection version where only large positive
#' values are selected. Uses the equal-tailed approach by inverting
#' the CDF of the one-sided truncated normal.
#'
#' @param y Numeric. Observed value (must be > ct).
#' @param p Numeric. Significance level (alpha). Default 0.05.
#' @param sigma Numeric. Standard deviation. Default 1.
#' @param ct Numeric. Selection threshold. Default qnorm(0.975).
#'
#' @return Numeric vector of length 2: c(lower, upper).
#' @keywords internal
find_shortest_onesided_ci <- function(y, p = 0.05, sigma = 1, ct = qnorm(0.975)) {
  # CDF that handles edge cases gracefully
  safe_cdf <- function(y_val, theta) {
    p_above <- 1 - pnorm((ct - theta) / sigma)
    if (p_above < 1e-300) return(if (y_val > ct) 1 else 0)
    if (y_val <= ct) return(0)
    (pnorm((y_val - theta) / sigma) - pnorm((ct - theta) / sigma)) / p_above
  }

  # Lower bound of CI: theta for which P(Y <= y | theta, Y > ct) = 1 - p/2
  f_lb <- function(theta) {
    safe_cdf(y, theta) - (1 - p / 2)
  }

  # Upper bound of CI: theta for which P(Y <= y | theta, Y > ct) = p/2
  f_ub <- function(theta) {
    safe_cdf(y, theta) - p / 2
  }

  # Search for lower bound: as theta increases, CDF(y|theta) decreases
  # Lower bound is where CDF = 1 - p/2 (large CDF, so theta is small)
  lower_bound <- uniroot(f_lb, c(y - 20 * sigma, y), tol = 1e-10)$root

  # Upper bound is where CDF = p/2 (small CDF, so theta is large)
  upper_bound <- uniroot(f_ub, c(y - 5 * sigma, y + 20 * sigma), tol = 1e-10)$root

  c(lower_bound, upper_bound)
}

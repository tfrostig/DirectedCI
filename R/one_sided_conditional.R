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
  log_tail <- pnorm(ct, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  ifelse(y <= ct, 0, exp(dnorm(y, mu, sigma, log = TRUE) - log_tail))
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
  tail_log <- function(x) pnorm(x, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  -expm1(tail_log(pmax(ct, y)) - tail_log(ct))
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
  log_tail <- pnorm(ct, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  qnorm(log_tail + log1p(-p), mu, sigma, lower.tail = FALSE, log.p = TRUE)
}

#' Equal-tailed CI after one-sided selection
#'
#' Computes the equal-tailed CI for a normal mean conditional on Y > ct.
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
  stopifnot(length(y) == 1L, is.finite(y), is.finite(ct), y > ct, sigma > 0, p > 0, p < 1)
  invert <- function(target) {
    fun <- function(theta) cdf_one_sided_tn(y, theta, sigma, ct) - target
    uniroot(fun, c(y - sigma, y + sigma), extendInt = "downX",
            check.conv = TRUE, tol = 1e-10)$root
  }
  c(invert(1 - p / 2), invert(p / 2))
}

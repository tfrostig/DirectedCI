#' @title User-Facing Wrappers for Marginal Confidence Intervals
#' @description User-friendly functions that handle standardization and
#'   transform results back to the original scale.

#' Direction Preferring Marginal Confidence Interval
#'
#' Computes a marginal (unconditional) direction-preferring confidence interval
#' for an estimator Y ~ N(mu, sigma^2).
#'
#' @param y Numeric. Observed estimator value.
#' @param sd Numeric > 0. Standard deviation of the estimator.
#' @param r Numeric >= 1. Inflation factor for acceptance region length.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param direction Character. Either "positive" or "negative". Default "positive".
#' @param mean Numeric. Mean of the estimator (for centering). Default 0.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' direction_preferring_marginal_ci(y = 3.0, sd = 1.5, r = 1.5, direction = "positive")
#' direction_preferring_marginal_ci(y = -2.0, sd = 1.0, r = 1.5, direction = "negative")
#'
#' @export
direction_preferring_marginal_ci <- function(y,
                                              sd,
                                              r,
                                              alpha = 0.05,
                                              direction = c("positive", "negative"),
                                              mean = 0,
                                              details = FALSE) {
  validate_y(y)
  validate_sd(sd)
  validate_r_marginal(r)
  validate_alpha(alpha)
  validate_mean(mean)
  validate_details(details)
  direction <- validate_direction(direction)
  z <- (y - mean) / sd
  if (direction == "positive") {
    ci_z <- dp_marginal_ci(z, r, alpha, details = TRUE)
  } else {
    ci_z <- dn_marginal_ci(z, r, alpha, details = TRUE)
  }
  format_ci_output(transform_ci_details(ci_z, sd, mean), details)
}

#' Modified Pratt Marginal Confidence Interval
#'
#' Computes a marginal (unconditional) Modified Pratt confidence interval
#' for an estimator Y ~ N(mu, sigma^2).
#'
#' @param y Numeric. Observed estimator value.
#' @param sd Numeric > 0. Standard deviation of the estimator.
#' @param r Numeric >= 1. Inflation factor. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param direction Character. Either "positive" or "negative". Default "positive".
#' @param mean Numeric. Mean of the estimator (for centering). Default 0.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' modified_pratt_marginal_ci(y = 2.5, sd = 1.0, r = 1.3, direction = "positive")
#'
#' @export
modified_pratt_marginal_ci <- function(y,
                                        sd,
                                        r = 1.3,
                                        alpha = 0.05,
                                        direction = c("positive", "negative"),
                                        mean = 0,
                                        details = FALSE) {
  validate_y(y)
  validate_sd(sd)
  validate_r_marginal(r)
  validate_alpha(alpha)
  validate_mean(mean)
  validate_details(details)
  direction <- validate_direction(direction)
  z <- (y - mean) / sd
  ci_z <- mp_marginal_ci(if (direction == "positive") z else -z,
                         r, alpha, details = TRUE)
  if (direction == "negative") ci_z <- reflect_ci_details(ci_z)
  format_ci_output(transform_ci_details(ci_z, sd, mean), details)
}

#' Shortest Marginal Confidence Interval
#'
#' Computes the shortest (symmetric) marginal confidence interval
#' for an estimator Y ~ N(mu, sigma^2).
#'
#' @param y Numeric. Observed estimator value.
#' @param sd Numeric > 0. Standard deviation of the estimator.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param mean Numeric. Mean of the estimator (for centering). Default 0.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @details
#' The shortest CI is symmetric with half-width
#' \eqn{z_{1-\alpha/2}} times `sd`.
#' No direction parameter is needed as it is symmetric.
#'
#' @examples
#' shortest_marginal_ci_wrapper(y = 2.0, sd = 1.0, alpha = 0.05)
#'
#' @export
shortest_marginal_ci_wrapper <- function(y,
                                          sd,
                                          alpha = 0.05,
                                          mean = 0,
                                          details = FALSE) {
  validate_y(y)
  validate_sd(sd)
  validate_alpha(alpha)
  validate_mean(mean)
  validate_details(details)
  z <- (y - mean) / sd
  ci_z <- shortest_marginal_ci(z, alpha, details = TRUE)
  format_ci_output(transform_ci_details(ci_z, sd, mean), details)
}

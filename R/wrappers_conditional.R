#' @title User-Facing Wrappers for Conditional Confidence Intervals
#' @description User-friendly functions that handle standardization and
#'   transform results back to the original scale.
#'   All conditional CIs require |y| > ct (significance condition).

#' Direction Preferring Conditional Confidence Interval
#'
#' Computes a conditional direction-preferring confidence interval for an
#' estimator Y ~ N(mu, sigma^2), conditional on significance (|Y/sd| > ct).
#'
#' @param y Numeric. Observed estimator value.
#' @param sd Numeric > 0. Standard deviation of the estimator.
#' @param ct Numeric > 0. Critical value on Z-scale. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor for acceptance region. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param direction Character. Either "positive" or "negative". Default "positive".
#' @param mean Numeric. Mean of the estimator (for centering). Default 0.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @details
#' The conditional CI is valid only when the observed statistic is significant,
#' i.e., when |y/sd| > ct. The function will stop with an error if this
#' condition is not met.
#'
#' @examples
#' # Significant positive result
#' direction_preferring_conditional_ci(y = 3.0, sd = 1.0, ct = qnorm(0.975),
#'                                      r = 1.3, direction = "positive")
#'
#' @export
direction_preferring_conditional_ci <- function(y,
                                                 sd,
                                                 ct = qnorm(0.975),
                                                 r = 1.3,
                                                 alpha = 0.05,
                                                 direction = c("positive", "negative"),
                                                 mean = 0,
                                                 details = FALSE) {
  validate_y(y)
  validate_sd(sd)
  validate_ct(ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  validate_mean(mean)
  validate_details(details)
  direction <- validate_direction(direction)
  z <- (y - mean) / sd
  validate_conditional_ci_input(z, ct)
  if (direction == "positive") {
    ci_z <- dp_conditional_ci(z, ct, r, alpha, details = TRUE)
  } else {
    ci_z <- dn_conditional_ci(z, ct, r, alpha, details = TRUE)
  }
  format_ci_output(transform_ci_details(ci_z, sd, mean), details)
}

#' Modified Pratt Conditional Confidence Interval
#'
#' Computes a conditional Modified Pratt confidence interval for an
#' estimator Y ~ N(mu, sigma^2), conditional on significance.
#'
#' @param y Numeric. Observed estimator value.
#' @param sd Numeric > 0. Standard deviation of the estimator.
#' @param ct Numeric > 0. Critical value on Z-scale. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param direction Character. Either "positive" or "negative". Default "positive".
#' @param mean Numeric. Mean of the estimator (for centering). Default 0.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' modified_pratt_conditional_ci(y = 3.0, sd = 1.0, ct = qnorm(0.975),
#'                                r = 1.3, direction = "positive")
#'
#' @export
modified_pratt_conditional_ci <- function(y,
                                           sd,
                                           ct = qnorm(0.975),
                                           r = 1.3,
                                           alpha = 0.05,
                                           direction = c("positive", "negative"),
                                           mean = 0,
                                           details = FALSE) {
  validate_y(y)
  validate_sd(sd)
  validate_ct(ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  validate_mean(mean)
  validate_details(details)
  direction <- validate_direction(direction)
  z <- (y - mean) / sd
  validate_conditional_ci_input(z, ct)
  ci_z <- mp_conditional_ci(if (direction == "positive") z else -z,
                            ct, r, alpha, details = TRUE)
  if (direction == "negative") ci_z <- reflect_ci_details(ci_z)
  format_ci_output(transform_ci_details(ci_z, sd, mean), details)
}

#' Shortest Conditional Confidence Interval
#'
#' Computes the shortest (symmetric) conditional confidence interval for an
#' estimator Y ~ N(mu, sigma^2), conditional on significance.
#'
#' @param y Numeric. Observed estimator value.
#' @param sd Numeric > 0. Standard deviation of the estimator.
#' @param ct Numeric > 0. Critical value on Z-scale. Default qnorm(0.975).
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param mean Numeric. Mean of the estimator (for centering). Default 0.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @details
#' The shortest CI is symmetric and does not have a direction parameter.
#' It provides the minimum-length CI with the specified coverage.
#'
#' @examples
#' shortest_conditional_ci_wrapper(y = 3.0, sd = 1.0, ct = qnorm(0.975), alpha = 0.05)
#'
#' @export
shortest_conditional_ci_wrapper <- function(y,
                                             sd,
                                             ct = qnorm(0.975),
                                             alpha = 0.05,
                                             mean = 0,
                                             details = FALSE) {
  validate_y(y)
  validate_sd(sd)
  validate_ct(ct)
  validate_alpha(alpha)
  validate_mean(mean)
  validate_details(details)
  z <- (y - mean) / sd
  validate_conditional_ci_input(z, ct)
  ci_z <- shortest_conditional_ci(z, ct, alpha, details = TRUE)
  format_ci_output(transform_ci_details(ci_z, sd, mean), details)
}

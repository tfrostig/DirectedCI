#' @title Direction Preferring Marginal Confidence Intervals and Acceptance Regions
#' @description Direction-preferring CI and AR for unconditional inference.
#'   These methods favor inference in a preferred direction (positive or negative).

#' Direction Preferring Marginal Acceptance Region
#'
#' Computes an acceptance region for a normal mean with asymmetric tail allocation.
#' The asymmetry is governed by relative length parameters r_l and r_u.
#'
#' @param theta Numeric. Parameter value (on Z-scale).
#' @param r_l Numeric >= 1. Inflation factor for the lower side.
#' @param r_u Numeric >= 1. Inflation factor for the upper side. Default 1.
#' @param switch_val Numeric. Switching point between allocation rules. Default 0.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @return List with components:
#'   \item{ar}{Numeric vector of length 4: c(ll, ul, lr, ur).
#'     For single interval, two values will be NA.}
#'   \item{length}{Numeric. Total length of the acceptance region.}
#'   \item{beta}{Numeric. Lower-tail type I error allocation.}
#'
#' @examples
#' dp_marginal_ar(theta = 0, r_l = 1.3, alpha = 0.05)
#' dp_marginal_ar(theta = 1, r_l = 1.3, r_u = 1, alpha = 0.05)
#'
#' @export
dp_marginal_ar <- function(theta, r_l, r_u = 1, switch_val = 0, alpha = 0.05) {
  validate_theta(theta)
  validate_r_marginal(r_l)
  validate_r_marginal(r_u)
  validate_switch(switch_val)
  validate_alpha(alpha)
  interval_length <- function(beta) {
    qnorm(1 - (alpha - beta)) - qnorm(beta)
  }

  eps <- .Machine$double.eps
  z_alpha2 <- qnorm(1 - alpha / 2)
  target_len_l <- r_l * 2 * z_alpha2
  target_len_u <- r_u * 2 * z_alpha2

  if (theta < switch_val) {
    if (theta < -z_alpha2 || r_l == 1) {
      beta <- alpha / 2
    } else {
      find_beta <- function(beta) interval_length(beta) - target_len_l
      beta <- uniroot(find_beta, c(eps, alpha / 2), tol = eps)$root
    }
  } else if (theta > switch_val) {
    if (theta > z_alpha2 || r_u == 1) {
      beta <- alpha / 2
    } else {
      find_beta <- function(beta) interval_length(beta) - target_len_u
      beta_left <- uniroot(find_beta, c(eps, alpha / 2 - eps), tol = eps)$root
      beta <- alpha - beta_left
    }
  } else {
    if (r_l == r_u) {
      beta <- alpha / 2
    } else {
      if (theta < -z_alpha2 || r_l == 1) {
        beta <- alpha / 2
      } else {
        find_beta <- function(beta) interval_length(beta) - target_len_l
        beta <- uniroot(find_beta, c(eps, alpha / 2 - eps), tol = eps)$root
      }
    }
  }

  lower <- theta + qnorm(beta)
  upper <- theta + qnorm(1 - (alpha - beta))

  list(ar = c(NA_real_, NA_real_, lower, upper),
       length = upper - lower, beta = beta)
}

#' Direction Preferring Marginal Confidence Interval (Positive Direction)
#'
#' Computes a direction-preferring CI for a normal mean favoring positive values.
#' Internal function operating on Z-scale.
#'
#' @param y Numeric. Observed test statistic (on Z-scale).
#' @param r_l Numeric >= 1. Inflation factor for acceptance region.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' dp_marginal_ci(y = 2.5, r_l = 1.5, alpha = 0.05)
#'
#' @export
dp_marginal_ci <- function(y, r_l, alpha = 0.05, details = FALSE) {
  validate_y(y)
  validate_r_marginal(r_l)
  validate_alpha(alpha)
  validate_details(details)
  spec <- dp_marginal_regime_spec(r_l, alpha)
  ci <- evaluate_dp_marginal_regime(y, spec)
  format_ci_output(ci, details)
}

dp_marginal_regime_spec <- function(r_l, alpha) {
  epsilon <- epsilon_from_r_marginal(r_l, alpha)
  z <- qnorm(1 - alpha / 2)
  c1 <- qnorm(epsilon)
  c0 <- c1 - z
  c2 <- -z
  c3 <- qnorm(1 - alpha + epsilon)
  c4 <- z
  list(c0 = c0, c1 = c1, c2 = c2, c3 = c3, c4 = c4,
       epsilon = epsilon, z = z, alpha = alpha, r = r_l)
}

evaluate_dp_marginal_regime <- function(y, spec) {
  with(spec, {
    if (y < c0) return(new_ci_details(y - z, y + z))
    if (y < c1) return(new_ci_details(y - z, y - qnorm(epsilon)))
    if (y < c2) return(new_ci_details(y - z, 0))
    if (y < 0) return(new_ci_details(y - z, y + z))
    if (y < c3) return(new_ci_details(y - qnorm(1 - alpha + epsilon), y + z))
    if (y < c4) return(new_ci_details(0, y + z, lower_closed = FALSE))
    new_ci_details(y - z, y + z)
  })
}

#' Direction Preferring Marginal Confidence Interval (Negative Direction)
#'
#' Computes a direction-preferring CI for a normal mean favoring negative values.
#' Uses reflection of dp_marginal_ci.
#'
#' @param y Numeric. Observed test statistic (on Z-scale).
#' @param r_l Numeric >= 1. Inflation factor for acceptance region.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @export
dn_marginal_ci <- function(y, r_l, alpha = 0.05, details = FALSE) {
  validate_details(details)
  ci <- dp_marginal_ci(-y, r_l, alpha, details = TRUE)
  format_ci_output(reflect_ci_details(ci), details)
}

#' @title Modified Pratt Marginal Confidence Intervals and Acceptance Regions
#' @description Modified Pratt CI and AR for unconditional inference.
#'   The MP method allows asymmetric allocation of type I error between tails.

#' Modified Pratt Marginal Acceptance Region
#'
#' Computes the Modified Pratt acceptance region for testing a normal mean.
#' The AR length is inflated by factor r in the non-preferred direction.
#'
#' @param theta Numeric. Parameter value (on Z-scale).
#' @param r Numeric >= 1. Inflation factor for AR length. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @return List with components:
#'   \item{ar}{Numeric vector of length 4: c(ll, ul, lr, ur).
#'     For single interval, two values will be NA.}
#'   \item{length}{Numeric. Total length of the acceptance region.}
#'
#' @examples
#' mp_marginal_ar(theta = 0, r = 1.3, alpha = 0.05)
#' mp_marginal_ar(theta = -1, r = 1.3, alpha = 0.05)
#'
#' @export
mp_marginal_ar <- function(theta, r = 1.3, alpha = 0.05) {
  validate_theta(theta)
  validate_r_marginal(r)
  validate_alpha(alpha)
  if (r == 1) return(shortest_marginal_ar(theta, alpha))
  f <- function(beta) {
    qnorm(1 - (alpha - beta)) - qnorm(beta) - r * (2 * qnorm(1 - alpha / 2))
  }

  eps <- .Machine$double.eps

  if (theta < 0) {
    beta_star <- uniroot(
      f,
      c(eps, alpha / 2 - eps),
      tol = eps
    )$root
    lower <- theta + qnorm(beta_star)
    upper <- theta + qnorm(1 - (alpha - beta_star))
  } else if (theta == 0) {
    lower <- theta + qnorm(alpha / 2)
    upper <- theta - qnorm(alpha / 2)
  } else {
    beta_left <- uniroot(
      f,
      c(eps, alpha / 2 - eps),
      tol = eps
    )$root
    beta_star <- alpha - beta_left
    lower <- theta + qnorm(beta_star)
    upper <- theta + qnorm(1 - (alpha - beta_star))
  }

  list(
    ar = c(NA_real_, NA_real_, lower, upper),
    length = upper - lower
  )
}

#' Modified Pratt Marginal Confidence Interval
#'
#' Computes the Modified Pratt confidence interval for a normal mean.
#' Prefers positive direction by default. The CI truncates at 0 for
#' certain y values to give more power to determine the sign.
#'
#' @references
#' Benjamini Y, Hochberg Y, Stark PB (1998). "Confidence Intervals with More
#' Power to Determine the Sign: Two Ends Constrain the Means." *Journal of the
#' American Statistical Association*, 93(441), 309--317.
#' \doi{10.1080/01621459.1998.10474112}
#'
#' @param y Numeric. Observed test statistic (on Z-scale).
#' @param r Numeric >= 1. Inflation factor. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param epsilon Deprecated numerical offset for open endpoints.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' mp_marginal_ci(y = 1.5, r = 1.3, alpha = 0.05)
#' mp_marginal_ci(y = -1.5, r = 1.3, alpha = 0.05)
#'
#' @export
mp_marginal_ci <- function(y, r = 1.3, alpha = 0.05, epsilon = 0,
                           details = FALSE) {
  validate_y(y)
  validate_r_marginal(r)
  validate_alpha(alpha)
  validate_epsilon_offset(epsilon)
  validate_details(details)
  ci <- evaluate_mp_marginal(abs(y), mp_marginal_regime_spec(r, alpha))
  if (y < 0) ci <- reflect_ci_details(ci)
  format_ci_output(ci, details, endpoint_offset = epsilon)
}

mp_marginal_regime_spec <- function(r, alpha) {
  tail_epsilon <- epsilon_from_r_marginal(r, alpha)
  list(
    z_short = qnorm(1 - alpha + tail_epsilon),
    z_alpha = qnorm(1 - alpha / 2),
    z_long = qnorm(1 - tail_epsilon)
  )
}

evaluate_mp_marginal <- function(y, spec) {
  with(spec, {
    if (y < z_short) return(new_ci_details(y - z_short, y + z_short))
    if (y < z_alpha) return(new_ci_details(0, y + z_short))
    if (y < z_long) {
      return(new_ci_details(0, y + z_short, lower_closed = FALSE))
    }
    new_ci_details(y - z_long, y + z_short)
  })
}

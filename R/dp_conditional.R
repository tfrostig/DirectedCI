#' @title Direction Preferring Conditional Confidence Intervals and Acceptance Regions
#' @description Direction-preferring CI and AR for conditional inference.
#'   Conditional on |Y| > ct, favoring a preferred direction.

#' Direction Preferring Conditional Acceptance Region (Positive Direction)
#'
#' Computes the direction-preferring acceptance region for testing a normal mean
#' conditional on significance, favoring positive values.
#'
#' @param theta Numeric. Parameter value (on Z-scale).
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor for AR length. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @return List with components:
#'   \item{ar}{Numeric vector of length 4: c(ll, ul, lr, ur).}
#'   \item{length}{Numeric. Total length of the acceptance region.}
#'
#' @examples
#' dp_conditional_ar(theta = 0, ct = qnorm(0.975), r = 1.3, alpha = 0.05)
#'
#' @export
dp_conditional_ar <- function(theta, ct = qnorm(0.975), r = 1.3, alpha = 0.05) {
  validate_theta(theta)
  validate_ct(ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  shortest <- shortest_conditional_ar(theta, ct, alpha)

  if (r == 1) {
    return(shortest)
  }

  theta_1_minus_shortest <- -theta_1_finder(ct, alpha)

  f <- function(lb) {
    difference <- diff_from_shortest_given_lb(
      target_len = r * shortest$length,
      lb = lb,
      theta = theta,
      ct = ct,
      alpha = alpha
    )
    if (is.finite(difference)) difference else .Machine$double.xmax
  }

  if (theta <= theta_1_minus_shortest) {
    ar <- shortest$ar
  } else if (theta <= 0) {
    lb <- uniroot(
      f,
      lower = quantile_tn_outer(1e-14, theta, ct),
      upper = min(shortest$ar, na.rm = TRUE),
      tol = 1e-12
    )
    ar <- cond_ar_given_lb(lb$root, theta, ct, alpha)
  } else {
    ar <- shortest$ar
  }

  list(ar = ar, length = calculate_ar_length(ar))
}

#' Direction Preferring Conditional CI (Positive Direction)
#'
#' Computes the direction-preferring CI for a normal mean conditional on
#' significance, favoring positive values.
#'
#' @param y Numeric. Observed test statistic (on Z-scale). Must satisfy |y| > ct.
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' dp_conditional_ci(y = 2.5, ct = qnorm(0.975), r = 1.3, alpha = 0.05)
#'
#' @export
dp_conditional_ci <- function(y, ct = qnorm(0.975), r = 1.3,
                              alpha = 0.05, details = FALSE) {
  validate_conditional_ci_input(y, ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  validate_details(details)
  if (r == 1) return(shortest_conditional_ci(y, ct, alpha, details))
  setup <- dp_conditional_ci_setup(y, ct, r, alpha)
  ci <- tryCatch(if (y < 0) {
    solve_dp_conditional_negative(y, setup)
  } else {
    solve_dp_conditional_positive(y, setup)
  }, error = function(e) {
    invert_ar_hull(y, function(theta) dp_conditional_ar(theta, ct, r, alpha))
  })
  format_ci_output(ci, details)
}

dp_conditional_ci_setup <- function(y, ct, r, alpha) {
  spec <- dp_conditional_regime_spec(ct, r, alpha)
  ar_func <- spec$ar_func
  spec$roots <- list(
    lower = function(theta) max(ar_func(theta), na.rm = TRUE) - y,
    upper = function(theta) min(ar_func(theta), na.rm = TRUE) - y
  )
  spec
}

dp_conditional_regime_spec <- function(ct, r, alpha) {
  cached_spec("dp_ci", cache_key(ct, r, alpha), function() {
    build_dp_conditional_regime_spec(ct, r, alpha)
  })
}

build_dp_conditional_regime_spec <- function(ct, r, alpha) {
  theta_r <- -find_tilde_1(ct, r, alpha)
  ar_func <- function(theta) dp_conditional_ar(theta, ct, r, alpha)$ar
  shortest_zero <- shortest_conditional_ar(0, ct, alpha)$ar
  thresholds <- c(
    neg1 = min(ar_func(theta_r), na.rm = TRUE),
    neg2 = min(ar_func(0), na.rm = TRUE),
    neg3 = min(shortest_zero, na.rm = TRUE),
    pos1 = max(ar_func(0), na.rm = TRUE),
    pos2 = max(shortest_zero, na.rm = TRUE)
  )
  list(ct = ct, r = r, alpha = alpha, theta_r = theta_r,
       ar_func = ar_func, thresholds = thresholds)
}

solve_dp_conditional_negative <- function(y, setup) {
  with(setup, {
    lower_alpha <- if (y < thresholds["neg1"]) alpha else alpha / 2
    lower <- find_first_root(roots$lower,
                             bounds_for_ci(y, ct, lower_alpha, TRUE))
    if (y < thresholds["neg1"] || y >= thresholds["neg3"] - EPS) {
      upper <- find_last_root(roots$upper, bounds_for_ci(y, ct, alpha, FALSE))
    } else if (y < thresholds["neg2"] - EPS) {
      upper <- find_last_root(roots$upper, c(theta_r + EPS, -EPS))
    } else {
      upper <- 0
    }
    new_ci_details(lower, upper)
  })
}

solve_dp_conditional_positive <- function(y, setup) {
  with(setup, {
    upper <- find_last_root(roots$upper, bounds_for_ci(y, ct, alpha, FALSE))
    if (y < thresholds["pos1"] - EPS) {
      lower <- find_first_root(roots$lower, c(-EPS, theta_r + EPS))
      return(new_ci_details(lower, upper))
    }
    if (y < thresholds["pos2"] - EPS) {
      return(new_ci_details(0, upper, lower_closed = FALSE))
    }
    lower <- find_first_root(roots$lower, bounds_for_ci(y, ct, alpha, TRUE))
    new_ci_details(lower, upper)
  })
}

#' Direction Preferring Conditional CI (Negative Direction)
#'
#' Computes the direction-preferring CI for a normal mean conditional on
#' significance, favoring negative values. Uses reflection of dp_conditional_ci.
#'
#' @param y Numeric. Observed test statistic (on Z-scale). Must satisfy |y| > ct.
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @export
dn_conditional_ci <- function(y, ct = qnorm(0.975), r = 1.3,
                              alpha = 0.05, details = FALSE) {
  validate_details(details)
  ci <- dp_conditional_ci(-y, ct, r, alpha, details = TRUE)
  format_ci_output(reflect_ci_details(ci), details)
}

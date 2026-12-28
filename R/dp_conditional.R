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
    diff_from_shortest_given_lb(
      target_len = r * shortest$length,
      lb = lb,
      theta = theta,
      ct = ct,
      alpha = alpha
    )
  }

  if (theta <= theta_1_minus_shortest) {
    ar <- shortest$ar
  } else if (theta <= 0) {
    bounds <- c(quantile_tn_outer(1e-14, theta, ct),
                min(shortest$ar, na.rm = TRUE) - EPS)
    ar <- cond_ar_given_lb(find_first_root(f, bounds), theta, ct, alpha)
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
  ci <- if (!setup$canonical) {
    invert_dp_conditional_branches(y, setup)
  } else if (y < 0) {
    solve_dp_conditional_negative(y, setup)
  } else {
    solve_dp_conditional_positive(y, setup)
  }
  format_ci_output(ci, details)
}

invert_dp_conditional_branches <- function(y, setup) {
  with(setup, {
    mp <- mp_conditional_regime_spec(ct, r, alpha)
    standard <- shortest_conditional_ci(y, ct, alpha, details = TRUE)
    if (y > 0) {
      if (y > mp$zalphahalf) return(standard)
      if (y >= thresholds[["pos1"]]) {
        return(new_ci_details(0, standard$upper, lower_closed = y == thresholds[["pos1"]]))
      }
      lower <- mp_conditional_transition_root(y, mp, c(-mp$thetatilde1, 0))
      return(new_ci_details(lower, standard$upper))
    }
    if (-y <= mp$zalphahalf || -y > mp$peak$x) return(standard)
    if (y >= thresholds[["neg2"]]) return(new_ci_details(standard$lower, 0))
    upper <- -mp_conditional_transition_root(-y, mp, c(0, mp$peak$theta))
    new_ci_details(standard$lower, upper)
  })
}

dp_conditional_ci_setup <- function(y, ct, r, alpha) {
  spec <- dp_conditional_regime_spec(ct, r, alpha)
  ar_func <- spec$ar_func
  spec$regime <- dp_conditional_regime_index(y, spec)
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
  canonical <- dp_conditional_regimes_are_ordered(
    ar_func, theta_r, thresholds, ct
  )
  list(ct = ct, r = r, alpha = alpha, theta_r = theta_r,
       ar_func = ar_func, thresholds = thresholds,
       canonical = canonical,
       regimes = dp_conditional_regime_table(ct, thresholds))
}

dp_conditional_regimes_are_ordered <- function(ar_func, theta_r,
                                               thresholds, ct) {
  b <- as.list(thresholds)
  ordered <- with(b, neg1 < neg2 && neg2 < neg3 && neg3 < -ct &&
                    ct < pos1 && pos1 < pos2)
  theta <- seq(theta_r, 0, length.out = 129)
  outer <- vapply(theta, function(value) {
    range(ar_func(value), na.rm = TRUE)
  }, numeric(2))
  ordered && all(diff(outer[1, ]) >= -1e-8) &&
    all(diff(outer[2, ]) >= -1e-8)
}

dp_conditional_regime_index <- function(y, spec) {
  b <- spec$thresholds
  if (y < b["neg1"]) return(1L)
  if (y < b["neg2"]) return(2L)
  if (y < b["neg3"]) return(3L)
  if (y < 0) return(4L)
  if (y <= b["pos1"]) return(5L)
  if (y <= b["pos2"]) return(6L)
  7L
}

dp_conditional_regime_table <- function(ct, thresholds) {
  data.frame(
    regime = 1:7,
    lower = c(-Inf, thresholds["neg1"], thresholds["neg2"],
              thresholds["neg3"], ct, thresholds["pos1"], thresholds["pos2"]),
    upper = c(thresholds["neg1"], thresholds["neg2"], thresholds["neg3"],
              -ct, thresholds["pos1"], thresholds["pos2"], Inf),
    lower_inclusive = c(FALSE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
    upper_inclusive = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE, FALSE),
    lower_formula = c("S_-(y)", "S_-(y)", "S_-(y)", "S_-(y)",
                      "D_-(y)", "0", "S_-(y)"),
    upper_formula = c("S_+(y)", "D_+(y)", "0", "S_+(y)",
                      "S_+(y)", "S_+(y)", "S_+(y)"),
    lower_closed = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE),
    upper_closed = TRUE,
    sign_determination = c("negative_strict", "negative_strict",
                           "negative_weak", "boundary_dependent",
                           "boundary_dependent", "positive_strict",
                           "positive_strict")
  )
}

solve_dp_conditional_negative <- function(y, setup) {
  with(setup, {
    standard <- shortest_conditional_ci(y, ct, alpha, details = TRUE)
    lower <- standard$lower
    if (regime %in% c(1L, 4L)) {
      upper <- standard$upper
    } else if (regime == 2L) {
      upper <- find_last_root(roots$upper, c(theta_r, 0))
    } else {
      upper <- 0
    }
    new_ci_details(lower, upper)
  })
}

solve_dp_conditional_positive <- function(y, setup) {
  with(setup, {
    standard <- shortest_conditional_ci(y, ct, alpha, details = TRUE)
    upper <- standard$upper
    if (regime == 5L) {
      lower <- find_first_root(roots$lower, c(theta_r, 0))
      return(new_ci_details(lower, upper))
    }
    if (regime == 6L) {
      return(new_ci_details(0, upper, lower_closed = FALSE))
    }
    lower <- standard$lower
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

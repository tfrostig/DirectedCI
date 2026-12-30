#' @title Modified Pratt Conditional Confidence Intervals and Acceptance Regions
#' @description Modified Pratt CI and AR for conditional inference.
#'   Conditional on |Y| > ct, with asymmetric error allocation.

#' Modified Pratt Conditional Acceptance Region
#'
#' Computes the Modified Pratt acceptance region for testing a normal mean
#' conditional on significance. Reflection of theta exchanges the two tails.
#'
#' @param theta Numeric. Parameter value (on Z-scale).
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor for AR length. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @return List with components:
#'   \item{ar}{Numeric vector of length 4: c(ll, ul, lr, ur). Absent tails have two NA entries.}
#'   \item{length}{Numeric. Total length of the acceptance region.}
#'
#' @examples
#' mp_conditional_ar(theta = 0, ct = qnorm(0.975), r = 1.3, alpha = 0.05)
#' mp_conditional_ar(theta = -1, ct = qnorm(0.975), r = 1.3, alpha = 0.05)
#'
#' @export
mp_conditional_ar <- function(theta, ct = qnorm(0.975), r = 1.3, alpha = 0.05) {
  validate_theta(theta)
  validate_ct(ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  if (r == 1) {
    return(shortest_conditional_ar(theta, ct, alpha))
  }

  tmp_theta <- if (theta <= 0) theta else -theta
  shortest <- shortest_conditional_ar(tmp_theta, ct, alpha)

  f <- function(lb) {
    diff_from_shortest_given_lb(
      target_len = r * shortest$length,
      lb = lb,
      theta = tmp_theta,
      ct = ct,
      alpha = alpha
    )
  }

  if (tmp_theta < 0) {
    lb <- uniroot(
      f,
      lower = quantile_tn_outer(.Machine$double.eps, tmp_theta, ct),
      upper = min(shortest$ar, na.rm = TRUE) - EPS,
      tol = EPS
    )
    ar <- cond_ar_given_lb(lb$root, tmp_theta, ct, alpha)
  } else {
    ar <- shortest$ar
  }

  if (theta > 0) {
    ar <- -rev(ar)
  }

  list(ar = ar, length = calculate_ar_length(ar))
}

#' Modified Pratt Conditional CI
#'
#' Computes the Modified Pratt CI for a normal mean conditional on significance.
#' Based on "Selection Adjusted Confidence Intervals with More Power to
#' Determine the Sign" by Weinstein, Fithian, and Benjamini (2013).
#'
#' @references
#' Weinstein A, Fithian W, Benjamini Y (2013). "Selection Adjusted Confidence
#' Intervals with More Power to Determine the Sign." *Journal of the American
#' Statistical Association*, 108(501), 165--176.
#' \doi{10.1080/01621459.2012.737740}
#'
#' @param y Numeric. Observed test statistic (on Z-scale). Must satisfy |y| > ct.
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param r Numeric >= 1. Inflation factor. Default 1.3.
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#' @param epsilon Deprecated numerical offset for open endpoints.
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' mp_conditional_ci(y = 2.5, ct = qnorm(0.975), r = 1.3, alpha = 0.05)
#' mp_conditional_ci(y = -2.5, ct = qnorm(0.975), r = 1.3, alpha = 0.05)
#'
#' @export
mp_conditional_ci <- function(y, ct = qnorm(0.975), r = 1.3,
                              alpha = 0.05, epsilon = 0, details = FALSE) {
  validate_conditional_ci_input(y, ct)
  validate_r_conditional(r)
  validate_alpha(alpha)
  validate_epsilon_offset(epsilon)
  validate_details(details)
  if (r == 1) return(shortest_conditional_ci(y, ct, alpha, details))
  ci <- tryCatch(mp_conditional_ci_details(y, ct, r, alpha),
    error = function(e) {
      invert_ar_hull(y, function(theta) mp_conditional_ar(theta, ct, r, alpha))
    })
  format_ci_output(ci, details, endpoint_offset = epsilon)
}

mp_conditional_ci_details <- function(y, ct, r, alpha) {
  spec <- mp_conditional_regime_spec(ct, r, alpha)
  x <- abs(y)
  lower <- mp_conditional_lower(x, spec)
  upper <- mp_conditional_upper(x, spec)
  ci <- new_ci_details(lower$value, upper,
                       lower_closed = lower$closed)
  if (y < 0) reflect_ci_details(ci) else ci
}

mp_conditional_regime_spec <- function(ct, r, alpha) {
  cached_spec("mp_ci", cache_key(ct, r, alpha), function() {
    build_mp_conditional_regime_spec(ct, r, alpha)
  })
}

mp_transition_peak <- function(ct, r, alpha, theta_tilde) {
  boundary <- function(theta) {
    Q <- conditional_selection_probability(theta, ct)
    radius <- -qnorm(alpha * Q / 2)
    span <- 2 * ct + 2 * r * (radius - ct)
    outside <- function(x) {
      (pnorm(theta - x) + pnorm(x - theta - span)) / Q - alpha
    }
    left <- theta + radius
    right <- span - ct
    if (right <= left || outside(right) <= 0) return(right)
    uniroot(outside, c(left, right), tol = 1e-13)$root
  }
  peak <- optimize(boundary, c(0, theta_tilde), maximum = TRUE, tol = 1e-12)
  points <- c(0, peak$maximum, theta_tilde)
  heights <- vapply(points, boundary, numeric(1))
  best <- which.max(heights)
  list(theta = points[best], x = heights[best])
}

build_mp_conditional_regime_spec <- function(ct, r, alpha) {
  Q <- function(theta) conditional_selection_probability(theta, ct)
  theta1 <- shortest_conditional_spec(ct, alpha)$theta1
  thetatilde1 <- find_tilde_1(ct, r, alpha)
  zalphahalf <- -qnorm(0.5 * alpha * Q(0))
  lzero <- 2 * (zalphahalf - ct)
  f3 <- function(x) {
    (pnorm(-x) + pnorm(x - 2 * ct - r * lzero)) / Q(0) - alpha
  }
  xtilde1 <- uniroot(f3, c(ct, zalphahalf), tol = 1e-13)$root
  xtilde2 <- 2 * ct + r * lzero - xtilde1
  ltilde1 <- shortest_conditional_ar(thetatilde1, ct, alpha)$length
  peak <- mp_transition_peak(ct, r, alpha, thetatilde1)
  list(ct = ct, r = r, alpha = alpha, Q = Q, theta1 = theta1,
       thetatilde1 = thetatilde1, zalphahalf = zalphahalf, peak = peak,
       xtilde1 = xtilde1, xtilde2 = xtilde2, ltilde1 = ltilde1)
}

mp_conditional_transition_root <- function(x, spec, interval) {
  with(spec, {
    objective <- function(theta) {
      prob <- Q(theta)
      length <- 2 * (-qnorm(alpha * prob / 2) - ct)
      (pnorm(theta - x) + pnorm(x - theta - 2 * ct - r * length)) / prob - alpha
    }
    values <- vapply(interval, objective, numeric(1))
    if (all(values > 0)) {
      inner <- if (interval[1] < 0) 1L else 2L
      minimum <- optimize(objective, interval, tol = 1e-12)
      if (minimum$objective < values[inner]) {
        interval[inner] <- minimum$minimum
        values[inner] <- minimum$objective
      }
    }
    if (prod(values) > 0 && min(abs(values)) < 1e-13) {
      return(interval[which.min(abs(values))])
    }
    uniroot(objective, interval, tol = 1e-13)$root
  })
}

mp_conditional_tail_lower <- function(x, spec) {
  with(spec, {
    objective <- function(theta) {
      width <- r * shortest_conditional_ar(theta, ct, alpha)$length
      (pnorm(theta + width - x) - pnorm(theta - x)) / Q(theta) - (1 - alpha)
    }
    standard <- shortest_conditional_ci_spec(ct, alpha)
    right <- shortest_conditional_lower(x, standard)
    uniroot(objective, c(thetatilde1, right), tol = 1e-12)$root
  })
}

mp_conditional_lower <- function(x, spec) {
  with(spec, {
    if (x < xtilde1) {
      value <- mp_conditional_transition_root(x, spec,
        c(-thetatilde1, 0))
      return(list(value = value, closed = TRUE))
    }
    if (x < zalphahalf) return(list(value = 0, closed = TRUE))
    if (x < xtilde2) return(list(value = 0, closed = FALSE))
    if (x <= peak$x) {
      value <- mp_conditional_transition_root(x, spec,
        c(0, peak$theta))
      return(list(value = value, closed = TRUE))
    }
    list(value = mp_conditional_tail_lower(x, spec), closed = TRUE)
  })
}

mp_conditional_upper <- function(x, spec) {
  with(spec, {
    objective <- function(theta) {
      width <- r * shortest_conditional_ar(theta, ct, alpha)$length
      (pnorm(theta - x) - pnorm(theta - x - width)) / Q(theta) - (1 - alpha)
    }
    standard <- shortest_conditional_ci_spec(ct, alpha)
    right <- shortest_conditional_upper(x, standard)
    uniroot(objective, c(0, right), tol = 1e-12)$root
  })
}

#' @title Shortest Conditional Confidence Intervals and Acceptance Regions
#' @description Shortest (symmetric) CI and AR for conditional inference.
#'   Conditional on |Y| > ct, where ct is the critical value.

#' Shortest Conditional Acceptance Region
#'
#' Computes the shortest acceptance region for testing a normal mean
#' conditional on significance (|Y| > ct).
#'
#' @param theta Numeric. Parameter value (on Z-scale).
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @return List with components:
#'   \item{ar}{Numeric vector of length 4: c(ll, ul, lr, ur).
#'     The acceptance region is [ll, ul] U [lr, ur]. NA indicates absence.}
#'   \item{length}{Numeric. Total length of the acceptance region.}
#'
#' @details
#' The acceptance region may consist of one or two disjoint intervals
#' depending on the value of theta. For theta near 0, the AR has two
#' components (one on each side of [-ct, ct]).
#'
#' @examples
#' shortest_conditional_ar(theta = 0, ct = qnorm(0.975), alpha = 0.05)
#' shortest_conditional_ar(theta = 2, ct = qnorm(0.975), alpha = 0.05)
#'
#' @export
shortest_conditional_ar <- function(theta, ct = qnorm(0.975), alpha = 0.05) {
  validate_theta(theta)
  validate_ct(ct)
  validate_alpha(alpha)
  spec <- shortest_conditional_spec(ct, alpha)
  ar <- shortest_conditional_positive_ar(abs(theta), spec)
  if (theta < 0) ar <- c(-ar[4], -ar[3], -ar[2], -ar[1])
  list(ar = ar, length = calculate_ar_length(ar))
}

conditional_selection_probability <- function(theta, ct) {
  1 - pnorm(ct + theta) + 1 - pnorm(ct - theta)
}

shortest_conditional_spec <- function(ct, alpha) {
  cached_spec("shortest_ar", cache_key(ct, alpha), function() {
    build_shortest_conditional_spec(ct, alpha)
  })
}

build_shortest_conditional_spec <- function(ct, alpha) {
  Q <- function(theta) conditional_selection_probability(theta, ct)
  f1 <- function(theta) {
    pnorm(ct + theta) - pnorm(ct - theta) - (1 - alpha) * Q(theta)
  }
  theta1 <- uniroot(f1, c(0, ct + qnorm(1 - alpha)), tol = 1e-12)$root
  f2 <- function(theta) 2 * pnorm(theta - ct) - 1 - (1 - alpha) * Q(theta)
  theta2 <- uniroot(f2, c(theta1, ct + qnorm(1 - alpha / 2)), tol = 1e-12)$root
  list(ct = ct, alpha = alpha, Q = Q, theta1 = theta1, theta2 = theta2)
}

shortest_conditional_positive_ar <- function(theta, spec) {
  with(spec, {
    if (theta == 0) {
      quantile <- qnorm(1 - alpha / 2 * Q(0))
      return(c(-quantile, -ct, ct, quantile))
    }
    if (theta < theta1) {
      quantile <- qnorm(1 - alpha / 2 * Q(theta))
      return(c(theta - quantile, -ct, ct, theta + quantile))
    }
    if (theta < theta2) {
      upper <- theta + qnorm(pnorm(ct - theta) + (1 - alpha) * Q(theta))
      return(c(NA_real_, NA_real_, ct, upper))
    }
    quantile <- qnorm(0.5 * (1 + (1 - alpha) * Q(theta)))
    c(NA_real_, NA_real_, theta - quantile, theta + quantile)
  })
}

#' @rdname shortest_conditional_ar
#' @export
Shortest.AR <- shortest_conditional_ar

#' Shortest Conditional Confidence Interval
#'
#' Computes the shortest confidence interval for a normal mean
#' conditional on significance (|Y| > ct).
#'
#' @param y Numeric. Observed test statistic (on Z-scale). Must satisfy |y| > ct.
#' @param ct Numeric > 0. Critical value. Default qnorm(0.975).
#' @param alpha Numeric in (0, 1). Significance level. Default 0.05.
#'
#' @param details Logical. Return endpoint topology when `TRUE`.
#'
#' @return Numeric bounds, or a topology-aware list when `details = TRUE`.
#'
#' @examples
#' shortest_conditional_ci(y = 2.5, ct = qnorm(0.975), alpha = 0.05)
#'
#' @export
shortest_conditional_ci <- function(y, ct = qnorm(0.975), alpha = 0.05,
                                    details = FALSE) {
  validate_conditional_ci_input(y, ct)
  validate_alpha(alpha)
  validate_details(details)
  format_ci_output(shortest_conditional_ci_details(y, ct, alpha), details)
}

shortest_conditional_ci_details <- function(y, ct, alpha) {
  spec <- shortest_conditional_ci_spec(ct, alpha)
  lower <- shortest_conditional_lower(abs(y), spec)
  upper <- shortest_conditional_upper(abs(y), spec)
  ci <- new_ci_details(lower, upper)
  if (y < 0) reflect_ci_details(ci) else ci
}

safe_uniroot <- function(fun, lower, upper, max_expand = 60) {
  values <- c(fun(lower), fun(upper))
  for (i in seq_len(max_expand)) {
    if (all(is.finite(values)) && prod(values) <= 0) {
      return(uniroot(fun, c(lower, upper), tol = 1e-12)$root)
    }
    midpoint <- (lower + upper) / 2
    width <- (upper - lower) * 1.5
    lower <- midpoint - width / 2
    upper <- midpoint + width / 2
    values <- c(fun(lower), fun(upper))
  }
  stop("safe_uniroot: failed to bracket a root.")
}

shortest_conditional_ci_spec <- function(ct, alpha) {
  cached_spec("shortest_ci", cache_key(ct, alpha), function() {
    build_shortest_conditional_ci_spec(ct, alpha)
  })
}

build_shortest_conditional_ci_spec <- function(ct, alpha) {
  spec <- shortest_conditional_spec(ct, alpha)
  with(spec, {
    x1 <- theta1 + qnorm(pnorm(ct - theta1) + (1 - alpha) * Q(theta1))
    x2 <- 2 * theta2 - ct
    objective <- function(theta) {
      argument <- pnorm(ct - theta) + (1 - alpha) * Q(theta)
      argument <- pmin(pmax(argument, .Machine$double.eps), 1 - .Machine$double.eps)
      denominator <- dnorm(qnorm(argument))
      if (!is.finite(denominator) || denominator <= .Machine$double.eps) return(Inf)
      1 + (-dnorm(ct - theta) +
        (1 - alpha) * (-dnorm(ct + theta) + dnorm(ct - theta))) / denominator
    }
    R <- safe_uniroot(objective, theta1, theta2)
    c(spec, list(x1 = x1, x2 = x2, R = R))
  })
}

shortest_conditional_lower <- function(y, spec) {
  with(spec, {
    if (y < x1) {
      objective <- function(theta) 2 * (1 - pnorm(y - theta)) - alpha * Q(theta)
      return(safe_uniroot(objective, -theta1 - 0.1, theta1))
    }
    if (y < x2) {
      objective <- function(theta) pnorm(y - theta) - pnorm(ct - theta) - (1 - alpha) * Q(theta)
      return(safe_uniroot(objective, R, theta2))
    }
    objective <- function(theta) 2 * pnorm(y - theta) - 1 - (1 - alpha) * Q(theta)
    safe_uniroot(objective, theta2, y)
  })
}

shortest_conditional_upper <- function(y, spec) {
  with(spec, {
    objective <- function(theta) 2 * pnorm(theta - y) - 1 - (1 - alpha) * Q(theta)
    safe_uniroot(objective, theta2, y + 2 * qnorm(1 - alpha / 2))
  })
}

#' @rdname shortest_conditional_ci
#' @param x Numeric observed statistic on the Z scale.
#' @export
Shortest.CI <- function(x, ct, alpha) {
  ci <- shortest_conditional_ci(x, ct, alpha, details = TRUE)
  list(lower = ci$lower, upper = ci$upper)
}

#' @title Shared Utilities for DirectedCI
#' @description Common constants and helper functions used across the package.

#' Small epsilon for numerical stability
#' @export
EPS <- sqrt(.Machine$double.eps)

#' Validate common CI/AR parameters
#'
#' @param alpha Significance level
#'
#' @return NULL (invisibly). Stops with error if validation fails
#' @keywords internal
validate_alpha <- function(alpha) {
  invalid <- !is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha) ||
    alpha <= 0 || alpha >= 1
  if (invalid) {
    stop("alpha must be a single numeric value in (0, 1).")
  }
  invisible(NULL)
}

validate_y <- function(y) {
  if (!is.numeric(y) || length(y) != 1 || !is.finite(y)) {
    stop("y must be a single finite numeric value.")
  }
  invisible(NULL)
}

validate_theta <- function(theta) {
  if (!is.numeric(theta) || length(theta) != 1 || !is.finite(theta)) {
    stop("theta must be a single finite numeric value.")
  }
  invisible(NULL)
}

validate_sd <- function(sd) {
  if (!is.numeric(sd) || length(sd) != 1 || !is.finite(sd) || sd <= 0) {
    stop("sd must be a single positive numeric value.")
  }
  invisible(NULL)
}

validate_mean <- function(mean) {
  if (!is.numeric(mean) || length(mean) != 1 || !is.finite(mean)) {
    stop("mean must be a single finite numeric value.")
  }
  invisible(NULL)
}

validate_ct <- function(ct) {
  if (!is.numeric(ct) || length(ct) != 1 || !is.finite(ct) || ct <= 0) {
    stop("ct must be a single positive numeric value.")
  }
  invisible(NULL)
}

validate_r_conditional <- function(r) {
  if (!is.numeric(r) || length(r) != 1 || !is.finite(r) || r < 1) {
    stop("r (inflation factor) must be a finite numeric value >= 1.")
  }
  invisible(NULL)
}

validate_r_marginal <- function(r) {
  if (!is.numeric(r) || length(r) != 1 || !is.finite(r) || r < 1) {
    stop("r (inflation factor) must be a finite numeric value >= 1.")
  }
  invisible(NULL)
}

validate_direction <- function(direction) {
  direction <- match.arg(direction, choices = c("positive", "negative"))
  direction
}

validate_switch <- function(switch_val) {
  if (!is.numeric(switch_val) || length(switch_val) != 1 ||
      !is.finite(switch_val)) {
    stop("switch_val must be a single finite numeric value.")
  }
  invisible(NULL)
}

validate_details <- function(details) {
  if (!is.logical(details) || length(details) != 1 || is.na(details)) {
    stop("details must be TRUE or FALSE.")
  }
  invisible(NULL)
}

validate_conditional_ci_input <- function(y, ct) {
  invalid <- !is.numeric(y) || length(y) != 1 || !is.finite(y) ||
    !is.numeric(ct) || length(ct) != 1 || !is.finite(ct) || ct <= 0
  if (invalid) stop("y and ct must be finite, with ct > 0.")
  if (abs(y) <= ct) {
    stop("Conditional confidence intervals require abs(y) > ct.")
  }
  invisible(NULL)
}

validate_epsilon_offset <- function(epsilon) {
  invalid <- !is.numeric(epsilon) || length(epsilon) != 1 ||
    !is.finite(epsilon) || epsilon < 0
  if (invalid) stop("epsilon must be a single non-negative finite value.")
  if (epsilon > 0) {
    warning("epsilon is deprecated; use details = TRUE for open endpoints.",
            call. = FALSE)
  }
  invisible(NULL)
}

find_roots_on_interval <- function(fun, interval, grid_size = 257) {
  interval <- sort(interval)
  grid <- seq(interval[1], interval[2], length.out = grid_size)
  values <- vapply(grid, function(x) tryCatch(fun(x), error = function(e) NA_real_),
                   numeric(1))
  roots <- grid[is.finite(values) & abs(values) <= 1e-12]
  pairs <- which(is.finite(head(values, -1)) & is.finite(tail(values, -1)) &
                   head(values, -1) * tail(values, -1) < 0)
  refined <- vapply(pairs, function(i) {
    tryCatch(uniroot(fun, grid[c(i, i + 1)], tol = 1e-12)$root,
             error = function(e) NA_real_)
  }, numeric(1))
  roots <- sort(unique(round(c(roots, refined[is.finite(refined)]), 12)))
  if (!length(roots)) stop("Unable to bracket a root on the expected interval.")
  roots
}

find_first_root <- function(fun, interval) {
  direct <- direct_interval_root(fun, interval)
  if (!is.null(direct)) return(direct)
  find_roots_on_interval(fun, interval)[1]
}

find_last_root <- function(fun, interval) {
  direct <- direct_interval_root(fun, interval)
  if (!is.null(direct)) return(direct)
  tail(find_roots_on_interval(fun, interval), 1)
}

direct_interval_root <- function(fun, interval) {
  interval <- sort(interval)
  values <- vapply(interval, function(x) tryCatch(fun(x), error = function(e) NA_real_),
                   numeric(1))
  if (any(!is.finite(values)) || prod(values) > 0) return(NULL)
  suppressWarnings(uniroot(fun, interval, tol = 1e-12)$root)
}

ar_contains_observation <- function(ar, y) {
  components <- list(ar[1:2], ar[3:4])
  any(vapply(components, function(bounds) {
    !anyNA(bounds) && bounds[1] <= y && y <= bounds[2]
  }, logical(1)))
}

refine_membership_boundary <- function(predicate, left, right, left_value) {
  for (i in seq_len(60)) {
    midpoint <- (left + right) / 2
    if (predicate(midpoint) == left_value) left <- midpoint else right <- midpoint
  }
  if (left == 0 || right == 0) return(0)
  (left + right) / 2
}

ar_inversion_grid <- function(y, ar_function, limit, grid_size,
                              seed_points = numeric()) {
  grid <- sort(unique(c(seq(-limit, limit, length.out = grid_size),
                        0, seed_points)))
  predicate <- function(theta) ar_contains_observation(ar_function(theta)$ar, y)
  accepted <- vapply(grid, predicate, logical(1))
  list(grid = grid, accepted = accepted, predicate = predicate)
}

invert_ar_hull <- function(y, ar_function, grid_size = 801,
                           seed_points = numeric()) {
  limit <- max(20, abs(y) + 10)
  scan <- ar_inversion_grid(y, ar_function, limit, grid_size, seed_points)
  for (i in seq_len(4)) {
    if (any(scan$accepted) && !scan$accepted[1] && !tail(scan$accepted, 1)) break
    limit <- limit * 2
    scan <- ar_inversion_grid(y, ar_function, limit, grid_size, seed_points)
  }
  indices <- which(scan$accepted)
  if (!length(indices)) stop("Acceptance-region inversion is empty.")
  first <- indices[1]; last <- tail(indices, 1)
  if (first == 1 || last == length(scan$grid)) stop("Inversion endpoints not bracketed.")
  lower <- refine_membership_boundary(scan$predicate,
    scan$grid[first - 1], scan$grid[first], FALSE)
  upper <- refine_membership_boundary(scan$predicate,
    scan$grid[last], scan$grid[last + 1], TRUE)
  zero_member <- ar_contains_observation(ar_function(0)$ar, y)
  new_ci_details(lower, upper,
    lower_closed = lower != 0 || zero_member,
    upper_closed = upper != 0 || zero_member)
}

#' @importFrom stats dnorm optimize pnorm qnorm uniroot
#' @importFrom utils head tail
NULL

utils::globalVariables(c("ar_max", "ar_min", "estimate", "method_label",
                         "name", "sar_max", "sar_min", "theta"))

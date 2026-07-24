ar_components <- function(ar) {
  Filter(function(x) !anyNA(x), list(ar[1:2], ar[3:4]))
}

normal_ar_mass <- function(ar, theta) {
  sum(vapply(ar_components(ar), function(x) {
    pnorm(x[2], theta) - pnorm(x[1], theta)
  }, numeric(1)))
}

conditional_ar_mass <- function(ar, theta, ct) {
  selected <- pnorm(-ct, theta) + 1 - pnorm(ct, theta)
  normal_ar_mass(ar, theta) / selected
}

ar_accepts <- function(ar, y) {
  any(vapply(ar_components(ar), function(x) x[1] <= y && y <= x[2], logical(1)))
}

bisect_membership <- function(predicate, left, right, left_value) {
  for (i in seq_len(60)) {
    midpoint <- (left + right) / 2
    if (predicate(midpoint) == left_value) left <- midpoint else right <- midpoint
  }
  (left + right) / 2
}

inversion_run <- function(grid, accepted, start, end, predicate) {
  lower <- if (start == 1) -Inf else {
    bisect_membership(predicate, grid[start - 1], grid[start], FALSE)
  }
  upper <- if (end == length(grid)) Inf else {
    bisect_membership(predicate, grid[end], grid[end + 1], TRUE)
  }
  c(lower = lower, upper = upper)
}

invert_ar_independently <- function(y, ar_function, limit = 24, size = 4801,
                                    seed_points = numeric()) {
  grid <- sort(unique(c(seq(-limit, limit, length.out = size), seed_points)))
  predicate <- function(theta) ar_accepts(ar_function(theta)$ar, y)
  accepted <- vapply(grid, predicate, logical(1))
  runs <- rle(accepted)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  components <- lapply(which(runs$values), function(i) {
    inversion_run(grid, accepted, starts[i], ends[i], predicate)
  })
  if (!length(components)) stop("Independent inversion is empty.")
  list(components = components,
       lower = components[[1]][1], upper = tail(components, 1)[[1]][2])
}

indicator_intervals <- function(predicate, support, size = 1601) {
  grid <- seq(support[1], support[2], length.out = size)
  accepted <- vapply(grid, predicate, logical(1))
  runs <- rle(accepted)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  lapply(which(runs$values), function(i) {
    inversion_run(grid, accepted, starts[i], ends[i], predicate)
  })
}

ci_mass <- function(theta, ci_function, support, ct = NULL, size = 1601) {
  contains <- function(y) {
    ci <- ci_function(y)
    ci[1] <= theta && theta <= ci[2]
  }
  intervals <- indicator_intervals(contains, support, size)
  mass <- sum(vapply(intervals, function(x) {
    pnorm(x[2], theta) - pnorm(x[1], theta)
  }, numeric(1)))
  if (is.null(ct)) return(mass)
  mass / (pnorm(-ct, theta) + 1 - pnorm(ct, theta))
}

expected_ci_length <- function(theta, ci_function, breaks = numeric()) {
  integrand <- function(y) {
    vapply(y, function(value) diff(ci_function(value)), numeric(1)) * dnorm(y, theta)
  }
  limits <- sort(unique(c(-12, breaks[breaks > -12 & breaks < 12], 12)))
  pieces <- Map(function(lower, upper) {
    integrate(integrand, lower, upper, subdivisions = 300, rel.tol = 1e-7)$value
  }, head(limits, -1), tail(limits, -1))
  sum(unlist(pieces))
}

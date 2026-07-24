ar_intervals <- function(ar) {
  Filter(function(bounds) !anyNA(bounds), list(ar[1:2], ar[3:4]))
}

normal_ar_probability <- function(ar, theta) {
  sum(vapply(ar_intervals(ar), function(bounds) {
    pnorm(bounds[2], theta) - pnorm(bounds[1], theta)
  }, numeric(1)))
}

conditional_ar_probability <- function(ar, theta, ct) {
  selected <- pnorm(-ct, theta) + 1 - pnorm(ct, theta)
  normal_ar_probability(ar, theta) / selected
}

ar_contains_y <- function(ar, y) {
  any(vapply(ar_intervals(ar), function(bounds) {
    bounds[1] <= y && y <= bounds[2]
  }, logical(1)))
}

bisect_transition <- function(predicate, left, right, left_inside, iterations = 60) {
  for (i in seq_len(iterations)) {
    midpoint <- (left + right) / 2
    if (predicate(midpoint) == left_inside) left <- midpoint else right <- midpoint
  }
  (left + right) / 2
}

reference_invert_ar <- function(y, ar_function, theta_limit = 20,
                                grid_size = 4001, seed_points = numeric()) {
  regular <- seq(-theta_limit, theta_limit, length.out = grid_size)
  grid <- sort(unique(c(regular, seed_points)))
  inside <- vapply(grid, function(theta) {
    ar_contains_y(ar_function(theta)$ar, y)
  }, logical(1))
  indices <- which(inside)
  if (!length(indices)) stop("Reference inversion found no accepted theta.")
  components <- reference_inversion_components(grid, inside, y, ar_function)
  lower <- components[[1]]$lower
  upper <- tail(components, 1)[[1]]$upper
  list(lower = lower, upper = upper,
       lower_closed = reference_endpoint_closed(lower, y, ar_function),
       upper_closed = reference_endpoint_closed(upper, y, ar_function),
       components = components)
}

reference_inversion_components <- function(grid, inside, y, ar_function) {
  runs <- rle(inside)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  lapply(which(runs$values), function(run) {
    lower <- refine_reference_lower(grid, inside, starts[run], y, ar_function)
    upper <- refine_reference_upper(grid, inside, ends[run], y, ar_function)
    list(lower = lower, upper = upper,
         lower_closed = reference_endpoint_closed(lower, y, ar_function),
         upper_closed = reference_endpoint_closed(upper, y, ar_function))
  })
}

refine_reference_lower <- function(grid, inside, index, y, ar_function) {
  if (index == 1) stop("Increase theta_limit for reference inversion.")
  predicate <- function(theta) ar_contains_y(ar_function(theta)$ar, y)
  bisect_transition(predicate, grid[index - 1], grid[index], FALSE)
}

refine_reference_upper <- function(grid, inside, index, y, ar_function) {
  if (index == length(grid)) stop("Increase theta_limit for reference inversion.")
  predicate <- function(theta) ar_contains_y(ar_function(theta)$ar, y)
  bisect_transition(predicate, grid[index], grid[index + 1], TRUE)
}

reference_endpoint_closed <- function(endpoint, y, ar_function) {
  if (abs(endpoint) > 1e-7) return(TRUE)
  ar_contains_y(ar_function(0)$ar, y)
}

ci_contains_theta <- function(ci, theta) {
  above <- theta > ci$lower || (theta == ci$lower && ci$lower_closed)
  below <- theta < ci$upper || (theta == ci$upper && ci$upper_closed)
  isTRUE(above && below)
}

integrate_ci_coverage <- function(theta, ci_function, support,
                                  conditional_ct = NULL, grid_size = 4001) {
  regions <- lapply(support, function(bounds) {
    indicator_regions(function(y) ci_contains_theta(ci_function(y), theta),
                      bounds, grid_size)
  })
  mass <- sum(vapply(unlist(regions, recursive = FALSE), function(bounds) {
    pnorm(bounds[2], theta) - pnorm(bounds[1], theta)
  }, numeric(1)))
  if (is.null(conditional_ct)) return(mass)
  mass / (pnorm(-conditional_ct, theta) + 1 - pnorm(conditional_ct, theta))
}

indicator_regions <- function(predicate, support, grid_size) {
  grid <- seq(support[1], support[2], length.out = grid_size)
  inside <- vapply(grid, predicate, logical(1))
  runs <- rle(inside)
  ends <- cumsum(runs$lengths)
  starts <- c(1, head(ends, -1) + 1)
  accepted <- which(runs$values)
  lapply(accepted, function(run) {
    refine_indicator_region(predicate, grid, starts[run], ends[run], inside)
  })
}

refine_indicator_region <- function(predicate, grid, start, end, inside) {
  lower <- if (start == 1) grid[1] else {
    bisect_transition(predicate, grid[start - 1], grid[start], FALSE)
  }
  upper <- if (end == length(grid)) tail(grid, 1) else {
    bisect_transition(predicate, grid[end], grid[end + 1], TRUE)
  }
  c(lower, upper)
}

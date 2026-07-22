#' Construct a topology-aware confidence interval
#'
#' @param lower Numeric lower bound.
#' @param upper Numeric upper bound.
#' @param lower_closed Whether the lower endpoint is included.
#' @param upper_closed Whether the upper endpoint is included.
#' @param reference Reference value for sign determination.
#'
#' @return A topology-aware confidence interval list.
#' @keywords internal
new_ci_details <- function(lower, upper, lower_closed = TRUE,
                           upper_closed = TRUE, reference = 0) {
  ci <- list(
    lower = lower,
    upper = upper,
    lower_closed = lower_closed,
    upper_closed = upper_closed,
    reference = reference
  )
  ci$contains_reference <- ci_contains(ci, reference)
  ci$zero_included <- ci_contains(ci, 0)
  ci$sign_determination <- classify_ci_sign(ci)
  class(ci) <- c("directed_ci_details", "list")
  ci
}

ci_contains <- function(ci, value) {
  above_lower <- value > ci$lower ||
    (value == ci$lower && ci$lower_closed)
  below_upper <- value < ci$upper ||
    (value == ci$upper && ci$upper_closed)
  isTRUE(above_lower && below_upper)
}

classify_ci_sign <- function(ci) {
  ref <- ci$reference
  if (ci$lower > ref || (ci$lower == ref && !ci$lower_closed)) {
    return("positive_strict")
  }
  if (ci$lower == ref && ci$lower_closed && ci$upper > ref) {
    return("positive_weak")
  }
  if (ci$upper < ref || (ci$upper == ref && !ci$upper_closed)) {
    return("negative_strict")
  }
  if (ci$upper == ref && ci$upper_closed && ci$lower < ref) {
    return("negative_weak")
  }
  "none"
}

reflect_ci_details <- function(ci) {
  new_ci_details(
    lower = -ci$upper,
    upper = -ci$lower,
    lower_closed = ci$upper_closed,
    upper_closed = ci$lower_closed,
    reference = -ci$reference
  )
}

transform_ci_details <- function(ci, scale, shift = 0) {
  new_ci_details(
    lower = shift + scale * ci$lower,
    upper = shift + scale * ci$upper,
    lower_closed = ci$lower_closed,
    upper_closed = ci$upper_closed,
    reference = shift + scale * ci$reference
  )
}

format_ci_output <- function(ci, details = FALSE, endpoint_offset = 0) {
  if (details) {
    return(ci)
  }
  bounds <- c(ci$lower, ci$upper)
  if (!ci$lower_closed && ci$lower == ci$reference) {
    bounds[1] <- bounds[1] + endpoint_offset
  }
  if (!ci$upper_closed && ci$upper == ci$reference) {
    bounds[2] <- bounds[2] - endpoint_offset
  }
  bounds
}

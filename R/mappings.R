#' Convert marginal inflation to tail allocation
#'
#' @param r Numeric inflation factor or vector of factors in `[1, Inf]`.
#' @param alpha Numeric significance level in `(0, 1)`.
#'
#' @return Numeric tail-allocation value or vector.
#' @export
epsilon_from_r_marginal <- function(r, alpha = 0.05) {
  validate_alpha(alpha)
  validate_mapping_r(r)
  vapply(r, marginal_epsilon_scalar, numeric(1), alpha = alpha)
}

marginal_epsilon_scalar <- function(r, alpha) {
  if (r == 1) return(alpha / 2)
  if (is.infinite(r)) return(0)
  target <- 2 * r * qnorm(1 - alpha / 2)
  objective <- function(log_epsilon) {
    epsilon <- exp(log_epsilon)
    lower <- qnorm(log_epsilon, log.p = TRUE)
    qnorm(1 - alpha + epsilon) - lower - target
  }
  log_epsilon <- uniroot(objective,
    c(log(.Machine$double.xmin), log(alpha / 2)), tol = 1e-12)$root
  exp(log_epsilon)
}

#' Convert marginal tail allocation to inflation
#'
#' @param epsilon Numeric tail allocation or vector in `[0, alpha / 2]`.
#' @inheritParams epsilon_from_r_marginal
#'
#' @return Numeric inflation factor or vector.
#' @export
r_from_epsilon_marginal <- function(epsilon, alpha = 0.05) {
  validate_alpha(alpha)
  validate_mapping_epsilon(epsilon, alpha)
  z <- qnorm(1 - alpha / 2)
  vapply(epsilon, function(e) {
    if (e == 0) return(Inf)
    (qnorm(1 - alpha + e) - qnorm(e)) / (2 * z)
  }, numeric(1))
}

#' Convert conditional inflation to tail allocation
#'
#' @param r Numeric inflation factor or vector of factors in `[1, Inf]`.
#' @param ct Positive finite selection threshold.
#' @param alpha Numeric significance level in `(0, 1)`.
#'
#' @return Numeric tail-allocation value or vector.
#' @export
epsilon_from_r_conditional <- function(r, ct = qnorm(0.975), alpha = 0.05) {
  validate_alpha(alpha)
  validate_ct(ct)
  validate_mapping_r(r)
  vapply(r, conditional_epsilon_scalar, numeric(1), ct = ct, alpha = alpha)
}

conditional_epsilon_scalar <- function(r, ct, alpha) {
  if (r == 1) return(alpha / 2)
  if (is.infinite(r)) return(0)
  objective <- function(epsilon) {
    r_from_epsilon_conditional(epsilon, ct, alpha) - r
  }
  uniroot(objective, c(.Machine$double.eps, alpha / 2),
          tol = .Machine$double.eps)$root
}

#' Convert conditional tail allocation to inflation
#'
#' @param epsilon Numeric tail allocation or vector in `[0, alpha / 2]`.
#' @inheritParams epsilon_from_r_conditional
#'
#' @return Numeric inflation factor or vector.
#' @export
r_from_epsilon_conditional <- function(epsilon, ct = qnorm(0.975), alpha = 0.05) {
  validate_alpha(alpha)
  validate_ct(ct)
  validate_mapping_epsilon(epsilon, alpha)
  standard_length <- shortest_conditional_ar(0, ct, alpha)$length
  vapply(epsilon, conditional_r_scalar, numeric(1), ct = ct,
         alpha = alpha, standard_length = standard_length)
}

conditional_r_scalar <- function(epsilon, ct, alpha, standard_length) {
  if (epsilon == 0) return(Inf)
  lower <- quantile_tn_outer(epsilon, 0, ct)
  upper <- quantile_tn_outer(1 - alpha + epsilon, 0, ct)
  ((-ct - lower) + (upper - ct)) / standard_length
}

validate_mapping_r <- function(r) {
  if (!is.numeric(r) || !length(r) || anyNA(r) || any(r < 1)) {
    stop("r must contain numeric inflation factors in [1, Inf].")
  }
  invisible(NULL)
}

validate_mapping_epsilon <- function(epsilon, alpha) {
  invalid <- !is.numeric(epsilon) || !length(epsilon) || anyNA(epsilon) ||
    any(!is.finite(epsilon)) || any(epsilon < 0) || any(epsilon > alpha / 2)
  if (invalid) stop("epsilon must contain finite values in [0, alpha / 2].")
  invisible(NULL)
}

interval_row <- function(ci) {
  stopifnot(is.finite(ci$lower), is.finite(ci$upper), ci$lower <= ci$upper)
  c(ci$lower, ci$upper, ci$lower_closed, ci$upper_closed)
}

interval_batch <- function(y, level, method, ct = NULL, r = 1.3) {
  fn <- if (is.null(ct)) {
    switch(method, Standard = shortest_marginal_ci, MP = mp_marginal_ci,
           "DP+" = dp_marginal_ci)
  } else {
    switch(method, Standard = shortest_conditional_ci, MP = mp_conditional_ci,
           "DP+" = dp_conditional_ci)
  }
  calculate <- function(i) {
    a <- level[if (length(level) == 1L) 1L else i]
    if (is.null(ct)) {
      ci <- if (method == "Standard") fn(y[i], alpha = a, details = TRUE) else
        fn(y[i], r, alpha = a, details = TRUE)
    } else {
      ci <- if (method == "Standard") fn(y[i], ct = ct, alpha = a, details = TRUE) else
        fn(y[i], ct = ct, r = r, alpha = a, details = TRUE)
    }
    interval_row(ci)
  }
  bounds <- vapply(seq_along(y), calculate, numeric(4))
  data.frame(lower = bounds[1, ], upper = bounds[2, ],
             lower_closed = as.logical(bounds[3, ]), upper_closed = as.logical(bounds[4, ]))
}

interval_scores <- function(ci, mu) {
  with(ci, {
    miss <- mu < lower | mu > upper | (mu == lower & !lower_closed) |
      (mu == upper & !upper_closed)
    weak <- (lower >= 0 & mu > 0) | (upper <= 0 & mu < 0)
    strict <- (mu > 0 & (lower > 0 | (lower == 0 & !lower_closed))) |
      (mu < 0 & (upper < 0 | (upper == 0 & !upper_closed)))
    data.frame(miss, weak, strict, len = upper - lower,
               minimum = pmax(0, lower) + pmin(0, upper))
  })
}

workers <- function() {
  n <- as.integer(Sys.getenv("DIRECTEDCI_CORES", "4"))
  if (is.na(n) || n < 1L || .Platform$OS.type == "windows") 1L else n
}

compute_batches <- function(ids, run) {
  result <- parallel::mclapply(ids, run, mc.cores = workers(), mc.set.seed = FALSE)
  if (!all(vapply(result, is.data.frame, logical(1)))) stop("Simulation batch failed")
  do.call(rbind, result)
}

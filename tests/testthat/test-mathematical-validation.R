compare_reference_inversion <- function(case) {
  reference <- reference_invert_ar(case$y, case$ar)
  expect_equal(case$ci$lower, reference$lower, tolerance = 1e-6)
  expect_equal(case$ci$upper, reference$upper, tolerance = 1e-6)
  if (abs(case$ci$lower) < 1e-7) {
    expect_identical(case$ci$lower_closed, reference$lower_closed)
  }
  if (abs(case$ci$upper) < 1e-7) {
    expect_identical(case$ci$upper_closed, reference$upper_closed)
  }
}

test_that("acceptance regions have exact nominal probability", {
  theta_values <- c(-8, -4.2, -2, -0.1, 0, 0.1, 2, 4.2, 8)
  alphas <- c(0.01, 0.05, 0.1)
  for (alpha in alphas) for (theta in theta_values) {
    marginal <- list(
      dp_marginal_ar(theta, 1.3, alpha = alpha),
      mp_marginal_ar(theta, 1.3, alpha),
      shortest_marginal_ar(theta, alpha)
    )
    conditional <- list(
      dp_conditional_ar(theta, r = 1.3, alpha = alpha),
      mp_conditional_ar(theta, r = 1.3, alpha = alpha),
      shortest_conditional_ar(theta, alpha = alpha)
    )
    expect_true(all(vapply(marginal, function(ar) {
      abs(normal_ar_probability(ar$ar, theta) - (1 - alpha)) <= 1e-10
    }, logical(1))))
    expect_true(all(vapply(conditional, function(ar) {
      abs(conditional_ar_probability(ar$ar, theta, qnorm(0.975)) -
            (1 - alpha)) <= 1e-10
    }, logical(1))))
  }
})

test_that("independent AR inversion matches representative CI functions", {
  marginal_cases <- list(
    list(y = -3, ar = function(t) dp_marginal_ar(t, 1.3),
         ci = dp_marginal_ci(-3, 1.3, details = TRUE)),
    list(y = 1.8, ar = function(t) dp_marginal_ar(t, 1.3),
         ci = dp_marginal_ci(1.8, 1.3, details = TRUE)),
    list(y = 2.5, ar = function(t) mp_marginal_ar(t, 1.3),
         ci = mp_marginal_ci(2.5, 1.3, details = TRUE)),
    list(y = 0.5, ar = shortest_marginal_ar,
         ci = shortest_marginal_ci(0.5, details = TRUE))
  )
  for (case in marginal_cases) compare_reference_inversion(case)
})

test_that("conditional DP seven-regime equation matches adaptive AR inversion", {
  ct <- qnorm(0.975)
  spec <- DirectedCI:::dp_conditional_regime_spec(ct, 1.3, 0.05)
  boundaries <- c(spec$thresholds, -ct, ct)
  ys <- unique(as.vector(outer(boundaries, c(-1e-8, 0, 1e-8), `+`)))
  ys <- ys[abs(ys) > ct]
  expect_equal(nrow(spec$regimes), 7)
  for (y in ys) {
    reference <- reference_invert_ar(
      y, function(theta) dp_conditional_ar(theta, ct, 1.3, 0.05),
      seed_points = c(spec$theta_r, 0)
    )
    ci <- dp_conditional_ci(y, ct, 1.3, 0.05, details = TRUE)
    expect_equal(c(ci$lower, ci$upper),
                 c(reference$lower, reference$upper), tolerance = 1e-6)
    if (ci$lower == 0) {
      expect_identical(ci$lower_closed, reference$lower_closed)
    }
    if (ci$upper == 0) {
      expect_identical(ci$upper_closed, reference$upper_closed)
    }
  }
})

test_that("conditional DP AR brackets roots at the former failure", {
  theta <- -0.78144729614257913
  ct <- qnorm(0.975)
  ar <- dp_conditional_ar(theta, ct, 1.3, 0.05)
  expect_equal(conditional_ar_probability(ar$ar, theta, ct), 0.95,
               tolerance = 1e-10)
})

test_that("conditional DP falls back to inversion when transitions reorder", {
  ct <- 3
  spec <- DirectedCI:::dp_conditional_regime_spec(ct, 2, 0.01)
  expect_false(spec$canonical)
  y <- -6.7525
  reference <- reference_invert_ar(
    y, function(theta) dp_conditional_ar(theta, ct, 2, 0.01),
    seed_points = c(spec$theta_r, 0)
  )
  ci <- dp_conditional_ci(y, ct, 2, 0.01)
  expect_equal(ci, c(reference$lower, reference$upper), tolerance = 1e-6)
})

test_that("validation exposes convex-hull overcoverage for disconnected DP inversion", {
  reference <- reference_invert_ar(-5, function(theta) {
    dp_marginal_ar(theta, 1.3)
  })
  package_ci <- dp_marginal_ci(-5, 1.3)
  expect_length(reference$components, 2)
  expect_equal(package_ci, c(reference$lower, reference$upper), tolerance = 1e-6)
  expect_gt(reference$components[[2]]$lower,
            reference$components[[1]]$upper)
})

test_that("marginal DP assigns y zero to the validated positive-side regime", {
  reference <- reference_invert_ar(0, function(theta) {
    dp_marginal_ar(theta, 1.3)
  })
  package_ci <- dp_marginal_ci(0, 1.3)
  expect_equal(package_ci, c(reference$lower, reference$upper), tolerance = 1e-6)
})

test_that("reflection identities preserve endpoint topology", {
  ys <- c(-5, -3, -1.8, 0, 1.8, 3, 5)
  for (y in ys) {
    positive <- dp_marginal_ci(-y, 1.3, details = TRUE)
    negative <- dn_marginal_ci(y, 1.3, details = TRUE)
    expect_equal(negative$lower, -positive$upper)
    expect_equal(negative$upper, -positive$lower)
    expect_identical(negative$lower_closed, positive$upper_closed)
    expect_identical(negative$upper_closed, positive$lower_closed)
  }
})

test_that("fixed-r marginal confidence intervals are nested in alpha", {
  alphas <- c(0.01, 0.025, 0.05, 0.1)
  functions <- list(
    dp = function(y, alpha) dp_marginal_ci(y, 1.3, alpha),
    mp = function(y, alpha) mp_marginal_ci(y, 1.3, alpha),
    standard = function(y, alpha) shortest_marginal_ci(y, alpha)
  )
  for (fun in functions) for (y in seq(-8, 8, by = 0.1)) {
    intervals <- lapply(alphas, function(alpha) fun(y, alpha))
    for (i in seq_len(length(intervals) - 1)) {
      expect_lte(intervals[[i]][1], intervals[[i + 1]][1] + 1e-7)
      expect_gte(intervals[[i]][2], intervals[[i + 1]][2] - 1e-7)
    }
  }
})

test_that("MP package implementations equal standalone references", {
  skip_if_not(file.exists("../../standalone_non_conditional_modified_pratt_ci.R"))
  skip_if_not(file.exists("../../standalone_modified_pratt_ci.R"))
  marginal_ref <- new.env(parent = globalenv())
  marginal_ref$SOURCED_AS_LIBRARY <- TRUE
  sys.source("../../standalone_non_conditional_modified_pratt_ci.R", marginal_ref)
  conditional_ref <- new.env(parent = globalenv())
  conditional_ref$SOURCED_AS_LIBRARY <- TRUE
  sys.source("../../standalone_modified_pratt_ci.R", conditional_ref)
  add <- function(a, b) a + b
  multiply <- function(a, b) a * b
  marginal_spec <- DirectedCI:::mp_marginal_regime_spec(1.3, 0.05)
  marginal_boundaries <- unlist(marginal_spec)
  marginal_y <- unique(c(seq(-8, 8, by = 0.25),
    as.vector(outer(c(-1, 1), outer(marginal_boundaries, c(-1e-8, 1e-8), add),
      multiply))))
  for (y in marginal_y) {
    expect_equal(mp_marginal_ci(y, 1.3), marginal_ref$ci_sym_nc(y, 1.3),
                 tolerance = 1e-8)
  }
  ct <- qnorm(0.975)
  conditional_spec <- DirectedCI:::mp_conditional_regime_spec(ct, 1.3, 0.05)
  boundaries <- c(ct, conditional_spec$xtilde1, conditional_spec$zalphahalf,
    conditional_spec$xtilde2, ct + 1.3 * conditional_spec$ltilde1)
  positive_y <- unique(c(seq(ct + 0.01, 8, by = 0.25),
    as.vector(outer(boundaries, c(-1e-8, 1e-8), add))))
  positive_y <- positive_y[positive_y > ct]
  selected_y <- c(-positive_y, positive_y)
  for (y in selected_y) {
    expected <- unname(conditional_ref$MP.CI(y, 1.3, ct, 0.05))
    expect_equal(mp_conditional_ci(y, ct, 1.3), expected, tolerance = 1e-8)
  }
  for (alpha in c(0.01, 0.1)) for (r in c(1.1, 1.5)) {
    expect_equal(mp_marginal_ci(4.2, r, alpha),
      marginal_ref$ci_sym_nc(4.2, r, alpha), tolerance = 1e-8)
    expected <- unname(conditional_ref$MP.CI(4.2, r, qnorm(0.95), alpha))
    expect_equal(mp_conditional_ci(4.2, qnorm(0.95), r, alpha),
      expected, tolerance = 1e-8)
  }
})

test_that("inversion preserves a boundary at zero and a distinct nearby root", {
  invert <- function(bound, closed) {
    region <- function(theta) {
      accept <- (theta > bound || (closed && theta == bound)) && theta <= 2
      list(ar = if (accept) c(-1, 1, NA, NA) else c(2, 3, NA, NA))
    }
    invert_ar_hull(0, region, grid_size = 100)
  }
  open <- invert(0, FALSE)
  closed <- invert(0, TRUE)
  near <- invert(1e-9, TRUE)
  expect_identical(open$lower, 0)
  expect_false(open$zero_included)
  expect_identical(closed$lower, 0)
  expect_true(closed$zero_included)
  expect_true(near$lower_closed)
  expect_lt(abs(near$lower - 1e-9), 1e-14)
})

test_that("the GWAS sensitivity cutoff gives an open zero, not a tiny positive limit", {
  ct <- qnorm(1 - 0.05 / 319222)
  ci <- dp_conditional_ci(5.59, ct = ct, r = 1.3, details = TRUE)
  expect_identical(ci$lower, 0)
  expect_false(ci$lower_closed)
  expect_identical(ci$sign_determination, "positive_strict")
})

test_that("large cutoffs preserve narrow accepted components on both sides", {
  ct <- qnorm(1 - 0.025 / 319222)
  y <- 5.92
  ar <- dp_conditional_ar(0.33774, ct)$ar
  expect_true(ar[3] < y && y < ar[4])
  expect_equal(dp_conditional_ci(y, ct), shortest_conditional_ci(y, ct),
               tolerance = 1e-10)
  expect_equal(dp_conditional_ci(y, ct)[1], 0.337274325591, tolerance = 1e-9)
  expect_equal(dn_conditional_ci(-y, ct), -rev(dp_conditional_ci(y, ct)))
  expect_equal(dn_conditional_ci(6.2715, ct)[1], 0.154217584698, tolerance = 1e-8)
})

test_that("MP follows the first crossing to the interior maximum", {
  ct <- qnorm(1 - 0.025 / 319222)
  spec <- DirectedCI:::mp_conditional_regime_spec(ct, 1.3, 0.05)
  expect_gt(spec$peak$x, ct + spec$r * spec$ltilde1)
  expect_lt(spec$peak$theta, spec$thetatilde1)
  ar <- mp_conditional_ar(0.16, ct)$ar
  expect_true(ar[3] < 6.26 && 6.26 < ar[4])
  expect_equal(mp_conditional_ci(6.26, ct)[1], 0.089876682704, tolerance = 1e-9)
  expect_equal(mp_conditional_ci(-6.26, ct), -rev(mp_conditional_ci(6.26, ct)))
  for (ci in list(mp_conditional_ci, dn_conditional_ci)) {
    expect_equal(ci(spec$peak$x, ct)[1], spec$peak$theta, tolerance = 1e-6)
    expect_lt(ci(spec$peak$x - 1e-7, ct)[1], spec$peak$theta)
    expect_gt(ci(spec$peak$x + 1e-7, ct)[1], spec$thetatilde1)
  }
})

test_that("MP solves the conditional probability equation at GWAS scale", {
  ct <- qnorm(1 - 0.025 / 319222)
  x <- 6.22616966160704
  lower <- mp_conditional_ci(x, ct)[1]
  expect_lt(abs(lower - 0.0293499548000888), 1e-11)
  q <- pnorm(lower - ct) + pnorm(-ct - lower)
  span <- 2 * ct + 2.6 * (-qnorm(0.025 * q) - ct)
  error <- (pnorm(lower - x) + pnorm(x - lower - span)) / q
  expect_equal(error, 0.05, tolerance = 1e-11)
  expect_lt(mp_conditional_ci(5.66043484713, ct)[1], -1e-6)
})

test_that("standalone MP agrees with inversion near the GWAS transitions", {
  path <- testthat::test_path("..", "..", "standalone_modified_pratt_ci.R")
  skip_if_not(file.exists(path))
  ref <- new.env(parent = globalenv())
  ref$SOURCED_AS_LIBRARY <- TRUE
  sys.source(path, ref)
  ct <- qnorm(1 - 0.025 / 319222)
  for (x in c(5.66043484713, 6.22616966160704, 6.26, -6.2715, 6.272)) {
    expect_equal(unname(ref$MP.CI(x, 1.3, ct)), mp_conditional_ci(x, ct),
                 tolerance = 1e-8)
  }
})

test_that("MP separates nearby crossings and brackets the far tail", {
  spec <- DirectedCI:::mp_conditional_regime_spec(1.96, 1.1, 0.01)
  below <- mp_conditional_ci(spec$xtilde1 - 1e-6, 1.96, 1.1, 0.01)
  above <- mp_conditional_ci(spec$xtilde2 + 1e-6, 1.96, 1.1, 0.01)
  expect_true(-2e-6 < below[1] && below[1] < 0)
  expect_true(0 < above[1] && above[1] < 2e-6)
  ct <- qnorm(1 - 0.05 / 319222)
  tail <- DirectedCI:::mp_conditional_ci_details(ct + 5, ct, 1.3, 0.05)
  expect_equal(tail$lower, 6.973936, tolerance = 1e-6)
  expect_equal(tail$upper, 11.762883, tolerance = 1e-6)
})

test_that("exact acceptance boundaries at zero retain the specified closure", {
  for (ct in c(qnorm(0.975), 3, qnorm(1 - 0.025 / 319222))) {
    for (a in c(0.025, 0.05)) {
      zero <- dp_conditional_ar(0, ct, 1.3, a)$ar
      for (y in range(zero, na.rm = TRUE)) {
        expect_true(dp_conditional_ci(y, ct, 1.3, a, details = TRUE)$zero_included)
      }
      z <- max(zero, na.rm = TRUE)
      expect_false(dp_conditional_ci(z + 1e-9, ct, 1.3, a, details = TRUE)$zero_included)
      std <- shortest_conditional_ar(0, ct, a)$ar
      expect_identical(shortest_conditional_ci(max(std), ct, a)[1], 0)
    }
  }
})

test_that("the hull includes an isolated component near a turning point", {
  y <- -4.337901044156171
  ar <- function(theta) dp_conditional_ar(theta, 3, 1.3, 0.1)
  expect_true(DirectedCI:::ar_contains_observation(ar(-0.336)$ar, y))
  ci <- dp_conditional_ci(y, 3, 1.3, 0.1)
  expect_equal(ci[2], -0.325174751357, tolerance = 1e-8)
  expect_true(DirectedCI:::ar_contains_observation(ar(ci[2] - 1e-6)$ar, y))
  expect_false(DirectedCI:::ar_contains_observation(ar(ci[2] + 1e-6)$ar, y))
})

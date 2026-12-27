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

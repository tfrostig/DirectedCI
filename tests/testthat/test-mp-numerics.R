test_that("MP preserves small tail allocations at the GWAS BY level", {
  a <- 0.05 * 14 / 319222
  r <- 1.3
  z <- 7.71823636704
  for (y in c(z - 1e-5, z + 1e-5, 8)) {
    ci <- mp_marginal_ci(y, r, a, details = TRUE)
    expect_lt(abs(ci$lower - max(0, y - z)), 1e-10)
    expect_identical(ci$lower_closed, y > z)
    expect_equal(mp_marginal_ci(-y, r, a), -rev(mp_marginal_ci(y, r, a)))
  }
  for (theta in c(-1, 1)) {
    ar <- mp_marginal_ar(theta, r, a)
    expect_lt(abs(ar$length - 2*r*qnorm(a/2, lower.tail = FALSE)), 1e-10)
    expect_lt(abs(max(abs(ar$ar - theta), na.rm = TRUE) - z), 1e-10)
  }
  expect_true(all(is.finite(mp_marginal_ci(12, r, 1e-8))))
  expect_gt(mp_marginal_ci(12, r, 1e-8)[1], 0)
})

test_that("conditional MP reflection preserves both tail positions", {
  for (ct in c(qnorm(.975), qnorm(1 - .025/319222))) {
    for (r in c(1, 1.3)) {
      for (theta in c(.16, 3)) {
        pos <- mp_conditional_ar(theta, ct, r)
        neg <- mp_conditional_ar(-theta, ct, r)
        expect_equal(pos$ar, -rev(neg$ar))
        expect_equal(pos$length, neg$length)
        expect_true(all(pos$ar[3:4] >= ct))
        if (theta == 3) expect_true(all(is.na(pos$ar[1:2])))
        if (theta == .16) expect_true(all(pos$ar[1:2] <= -ct))
      }
    }
  }
})

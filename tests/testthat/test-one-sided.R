test_that("one-sided tails and inversions remain accurate near selection", {
  ct <- 1.96
  for (mu in c(-50, -2, 3)) {
    probs <- c(0.025, 0.5, 0.975)
    y <- quantile_one_sided_tn(probs, mu, ct = ct)
    expect_equal(cdf_one_sided_tn(y, mu, ct = ct), probs, tolerance = 1e-9)
    area <- integrate(pdf_one_sided_tn, ct, Inf, mu = mu, ct = ct)$value
    expect_equal(area, 1, tolerance = 1e-6)
  }
  for (y in c(1.97, 2.2, 5)) {
    ci <- find_shortest_onesided_ci(y, ct = ct)
    expect_equal(cdf_one_sided_tn(y, ci, ct = ct), c(.975, .025), tolerance = 1e-8)
  }
  expect_error(find_shortest_onesided_ci(ct, ct = ct))
})

test_that("all public AR and CI functions reject invalid inputs", {
  expect_error(dp_marginal_ar(0, 0.9), ">= 1")
  expect_error(dp_marginal_ar(0, 1.3, r_u = Inf), "finite")
  expect_error(mp_marginal_ar(NA, 1.3), "theta")
  expect_error(shortest_marginal_ci(Inf), "y")
  expect_error(dp_conditional_ar(0, ct = 0), "ct")
  expect_error(mp_conditional_ar(0, r = 0.9), ">= 1")
  expect_error(shortest_conditional_ar(0, alpha = 1), "alpha")
  expect_error(dp_conditional_ci(1), "abs\\(y\\) > ct")
  expect_error(mp_conditional_ci(1), "abs\\(y\\) > ct")
  expect_error(shortest_conditional_ci(1), "abs\\(y\\) > ct")
  expect_error(dp_conditional_ci(3, ct = Inf), "y and ct must be finite")
})

test_that("topology distinguishes strict, weak, and reflected sign states", {
  dp_strict <- dp_marginal_ci(1.8, 1.3, details = TRUE)
  mp_weak <- mp_marginal_ci(1.8, 1.3, details = TRUE)
  expect_equal(dp_strict$lower, 0)
  expect_false(dp_strict$lower_closed)
  expect_false(dp_strict$zero_included)
  expect_identical(dp_strict$sign_determination, "positive_strict")
  expect_true(mp_weak$lower_closed)
  expect_true(mp_weak$zero_included)
  expect_identical(mp_weak$sign_determination, "positive_weak")
  reflected <- dn_marginal_ci(-1.8, 1.3, details = TRUE)
  expect_identical(reflected$sign_determination, "negative_strict")
  expect_false(reflected$upper_closed)
})

test_that("numeric output remains bounds-only and uses exact zero", {
  ci <- dp_marginal_ci(1.8, 1.3)
  expect_type(ci, "double")
  expect_length(ci, 2)
  expect_identical(ci[1], 0)
})

test_that("r and epsilon mappings are monotone and round trip", {
  r <- c(1, 1.1, 1.3, 1.5, 2, Inf)
  marginal_epsilon <- epsilon_from_r_marginal(r)
  conditional_epsilon <- epsilon_from_r_conditional(r)
  expect_true(all(diff(marginal_epsilon) <= 0))
  expect_true(all(diff(conditional_epsilon) <= 0))
  expect_equal(r_from_epsilon_marginal(marginal_epsilon), r,
               tolerance = 1e-8)
  expect_equal(r_from_epsilon_conditional(conditional_epsilon), r,
               tolerance = 1e-9)
})

test_that("legacy shortest adapters retain their output contracts", {
  ar <- Shortest.AR(0, qnorm(0.975), 0.05)
  ci <- Shortest.CI(2.5, qnorm(0.975), 0.05)
  expect_named(ar, c("ar", "length"))
  expect_named(ci, c("lower", "upper"))
})

test_that("MP conditional root bracketing covers the regression point", {
  expect_silent(ar <- mp_conditional_ar(-4.2, r = 1.3, alpha = 0.01))
  expect_equal(conditional_ar_probability(ar$ar, -4.2, qnorm(0.975)),
               0.99, tolerance = 1e-10)
})

validation_manuscript <- function() {
  root <- testthat::test_path("..", "..")
  local <- file.path(root, "manuscript", "Conditional_Confidence_Intervals", "mainJAJA_revised.tex")
  if (file.exists(local)) local else file.path(root, "context", "manuscript.MD")
}

test_that("active manuscript text has no inconsistent epsilon literals", {
  path <- validation_manuscript()
  skip_if_not(file.exists(path))
  active <- paste(sub("%.*$", "", readLines(path, warn = FALSE)), collapse = "\n")
  forbidden <- c("2\\.4\\s*(?:\\\\cdot|×)\\s*10",
                 "2\\.8\\s*(?:\\\\cdot|×)\\s*10",
                 "6\\.6\\s*(?:\\\\cdot|×)\\s*10")
  expect_false(any(vapply(forbidden, grepl, logical(1), x = active, perl = TRUE)))
})

test_that("generated equations use unambiguous selected-support notation", {
  root <- testthat::test_path("..", "..")
  marginal <- file.path(root, "validation", "generated", "mp_marginal_equations.tex")
  conditional <- file.path(root, "validation", "generated", "mp_conditional_equations.tex")
  skip_if_not(all(file.exists(c(marginal, conditional))))
  expect_match(paste(readLines(marginal), collapse = "\n"), "eq:ci_mp")
  expect_match(paste(readLines(conditional), collapse = "\n"), "eq:ci_cmp")
  expect_match(paste(readLines(conditional), collapse = "\n"),
               "\\\\(?:Icond|Acond)|\\\\mathcal H\\^\\{\\\\mathrm\\{sel\\}\\}")
})

test_that("private manuscript uses the generated equation labels", {
  manuscript <- validation_manuscript()
  skip_if_not(file.exists(manuscript) && basename(manuscript) == "mainJAJA_revised.tex")
  active <- paste(sub("%.*$", "", readLines(manuscript, warn = FALSE)), collapse = "\n")
  expect_match(active, "\\\\label\\{eq:ci_mp\\}")
  expect_match(active, "\\\\label\\{eq:ci_cmp\\}")
  expect_false(grepl("\\\\pp|\\\\mathcal [IA]\\^c", active))
})

test_that("manuscript registry covers every active equation, figure, and table", {
  root <- testthat::test_path("..", "..")
  manuscript <- validation_manuscript()
  registry_path <- file.path(root, "validation", "generated",
                             "manuscript_code_map.csv")
  skip_if_not(all(file.exists(c(manuscript, registry_path))))
  active <- sub("%.*$", "", readLines(manuscript, warn = FALSE))
  matches <- gregexpr("\\\\label\\{(?:eq:|fig:|tab:)[^}]+\\}", active,
                      perl = TRUE)
  labels <- unique(gsub("^\\\\label\\{|\\}$", "", unlist(regmatches(active, matches))))
  registry <- read.csv(registry_path, stringsAsFactors = FALSE)
  expect_setequal(labels, registry$label)
  expect_true(all(file.exists(file.path(root, registry$produced_file))))
})

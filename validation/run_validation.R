if (!requireNamespace("DirectedCI", quietly = TRUE)) {
  stop("Install the local DirectedCI package before running validation.")
}
library(DirectedCI)

source("validation/reference_math.R")
source("validation/generate_manuscript.R")

validation_grid <- function() {
  list(theta = seq(-8, 8, by = 0.5), r = c(1, 1.1, 1.3, 1.5, 2),
       alpha = c(0.01, 0.025, 0.05, 0.10),
       ct = c(qnorm(0.95), qnorm(0.975), 3))
}

ar_probability_rows <- function(grid) {
  rows <- list()
  add <- function(setting, method, theta, r, alpha, ct, probability) {
    rows[[length(rows) + 1]] <<- data.frame(setting, method, theta, r, alpha,
      ct = if (is.null(ct)) NA_real_ else ct, probability,
      error = abs(probability - (1 - alpha)))
  }
  for (alpha in grid$alpha) for (r in grid$r) for (theta in grid$theta) {
    marginal <- list(dp = dp_marginal_ar(theta, r, alpha = alpha),
                     mp = mp_marginal_ar(theta, r, alpha),
                     standard = shortest_marginal_ar(theta, alpha))
    for (method in names(marginal)) add("marginal", method, theta, r, alpha,
      NULL, normal_ar_mass(marginal[[method]]$ar, theta))
    for (ct in grid$ct) {
      conditional <- list(dp = dp_conditional_ar(theta, ct, r, alpha),
                          mp = mp_conditional_ar(theta, ct, r, alpha),
                          standard = shortest_conditional_ar(theta, ct, alpha))
      for (method in names(conditional)) add("conditional", method, theta, r,
        alpha, ct, conditional_ar_mass(conditional[[method]]$ar, theta, ct))
    }
  }
  do.call(rbind, rows)
}

inversion_rows <- function() {
  ys <- c(-5, -3, -1.8, 0, 1.8, 3, 5)
  rows <- lapply(ys, function(y) {
    ref <- invert_ar_independently(y, function(theta) dp_marginal_ar(theta, 1.3))
    ci <- dp_marginal_ci(y, 1.3, details = TRUE)
    data.frame(y, package_lower = ci$lower, package_upper = ci$upper,
      reference_lower = ref$lower, reference_upper = ref$upper,
      components = length(ref$components),
      max_bound_error = max(abs(c(ci$lower - ref$lower, ci$upper - ref$upper))))
  })
  do.call(rbind, rows)
}

conditional_inversion_rows <- function() {
  ct <- qnorm(0.975); r <- 1.3; alpha <- 0.05
  dp_setup <- DirectedCI:::dp_conditional_ci_setup(ct + 1, ct, r, alpha)
  mp_spec <- DirectedCI:::mp_conditional_regime_spec(ct, r, alpha)
  cases <- list(
    list(method = "dp", y = 3, ci = dp_conditional_ci,
         ar = dp_conditional_ar),
    list(method = "dp_boundary", y = dp_setup$thresholds["pos1"] + 1e-8,
         ci = dp_conditional_ci, ar = dp_conditional_ar),
    list(method = "mp", y = -3, ci = mp_conditional_ci,
         ar = mp_conditional_ar),
    list(method = "mp_boundary", y = mp_spec$xtilde1 + 1e-8,
         ci = mp_conditional_ci, ar = mp_conditional_ar),
    list(method = "standard", y = 3, ci = function(y, ct, r, alpha, details) {
      shortest_conditional_ci(y, ct, alpha, details)
    }, ar = function(theta, ct, r, alpha) shortest_conditional_ar(theta, ct, alpha))
  )
  rows <- lapply(cases, function(case) {
    ref <- invert_ar_independently(case$y,
      function(theta) case$ar(theta, ct, r, alpha), size = 1201)
    ci <- case$ci(case$y, ct, r, alpha, details = TRUE)
    data.frame(method = case$method, y = case$y, package_lower = ci$lower,
      package_upper = ci$upper, reference_lower = ref$lower,
      reference_upper = ref$upper, components = length(ref$components),
      max_bound_error = max(abs(c(ci$lower - ref$lower, ci$upper - ref$upper))))
  })
  do.call(rbind, rows)
}

conditional_dp_regime_rows <- function(grid) {
  rows <- list()
  for (ct in grid$ct) for (r in grid$r[grid$r > 1]) {
    for (alpha in grid$alpha) {
      spec <- DirectedCI:::dp_conditional_regime_spec(ct, r, alpha)
      boundary_y <- as.vector(outer(
        c(spec$thresholds, -ct, ct), c(-1e-8, 0, 1e-8), `+`
      ))
      dense_y <- c(seq(-8, -ct - 0.01, length.out = 9),
                   seq(ct + 0.01, 8, length.out = 9))
      ys <- unique(c(boundary_y[abs(boundary_y) > ct], dense_y))
      ar <- function(theta) dp_conditional_ar(theta, ct, r, alpha)
      seeds <- c(spec$theta_r, 0)
      minimum <- optimize(function(t) min(ar(t)$ar, na.rm = TRUE), seeds, tol = 1e-10)
      seeds <- c(seeds, minimum$minimum, DirectedCI:::shortest_conditional_spec(ct, alpha)$theta1)
      for (y in ys) {
        ref <- invert_ar_independently(y, ar, size = 1201, seed_points = seeds)
        ci <- dp_conditional_ci(y, ct, r, alpha, details = TRUE)
        zero_member <- ar_accepts(ar(0)$ar, y)
        topology <- (ci$lower != 0 ||
          identical(ci$lower_closed, zero_member)) &&
          (ci$upper != 0 ||
          identical(ci$upper_closed, zero_member))
        rows[[length(rows) + 1]] <- data.frame(
          ct, r, alpha, canonical = spec$canonical, y,
          regime = if (spec$canonical) {
            DirectedCI:::dp_conditional_regime_index(y, spec)
          } else NA_integer_,
          max_bound_error = max(abs(c(ci$lower - ref$lower, ci$upper - ref$upper))),
          topology_matches = topology
        )
      }
    }
  }
  do.call(rbind, rows)
}

nesting_rows <- function(grid) {
  rows <- list()
  add <- function(method, rule, y, a1, a2, outer, inner) {
    rows[[length(rows) + 1]] <<- data.frame(method, rule, y, alpha_outer = a1,
      alpha_inner = a2, nested = outer[1] <= inner[1] + 1e-7 &&
        outer[2] >= inner[2] - 1e-7)
  }
  methods <- list(dp = function(y, r, a) dp_marginal_ci(y, r, a),
                  mp = function(y, r, a) mp_marginal_ci(y, r, a),
                  standard = function(y, r, a) shortest_marginal_ci(y, a))
  for (method in names(methods)) for (r in grid$r) for (y in seq(-8, 8, .1)) {
    for (i in seq_len(length(grid$alpha) - 1)) {
      a1 <- grid$alpha[i]; a2 <- grid$alpha[i + 1]
      add(method, "fixed_r", y, a1, a2, methods[[method]](y, r, a1),
          methods[[method]](y, r, a2))
    }
  }
  epsilon <- 0.001
  for (y in seq(-8, 8, .1)) for (i in seq_len(length(grid$alpha) - 1)) {
    a1 <- grid$alpha[i]; a2 <- grid$alpha[i + 1]
    outer <- dp_marginal_ci(y, r_from_epsilon_marginal(epsilon, a1), a1)
    inner <- dp_marginal_ci(y, r_from_epsilon_marginal(epsilon, a2), a2)
    add("dp", "fixed_epsilon", y, a1, a2, outer, inner)
  }
  do.call(rbind, rows)
}

conditional_nesting_rows <- function(grid) {
  rows <- list()
  methods <- list(dp = dp_conditional_ci, mp = mp_conditional_ci,
                  standard = function(y, ct, r, alpha) shortest_conditional_ci(y, ct, alpha))
  for (ct in grid$ct) for (r in grid$r) {
    ys <- c(seq(-8, -ct - 0.05, by = 0.25), seq(ct + 0.05, 8, by = 0.25))
    for (method in names(methods)) for (y in ys) {
      intervals <- lapply(grid$alpha, function(alpha) methods[[method]](y, ct, r, alpha))
      for (i in seq_len(length(intervals) - 1)) {
        outer <- intervals[[i]]; inner <- intervals[[i + 1]]
        rows[[length(rows) + 1]] <- data.frame(method, ct, r, y,
          alpha_outer = grid$alpha[i], alpha_inner = grid$alpha[i + 1],
          nested = outer[1] <= inner[1] + 1e-6 && outer[2] >= inner[2] - 1e-6)
      }
    }
  }
  do.call(rbind, rows)
}

conditional_scan_rows <- function(grid) {
  rows <- list()
  for (ct in grid$ct) for (r in grid$r) for (alpha in grid$alpha) {
    thresholds <- if (r == 1) numeric() else {
      DirectedCI:::dp_conditional_ci_setup(ct + 1, ct, r, alpha)$thresholds
    }
    boundaries <- unique(c(-ct, ct, thresholds))
    ys <- as.vector(outer(boundaries, c(-1e-8, 1e-8), `+`))
    ys <- ys[abs(ys) > ct]
    for (y in ys) for (method in c("dp", "mp", "standard")) {
      fun <- switch(method, dp = dp_conditional_ci, mp = mp_conditional_ci,
                    standard = function(y, ct, r, alpha) shortest_conditional_ci(y, ct, alpha))
      error <- tryCatch({ fun(y, ct, r, alpha); NA_character_ },
                        error = conditionMessage)
      rows[[length(rows) + 1]] <- data.frame(method, ct, r, alpha, y, error)
    }
  }
  do.call(rbind, rows)
}

mapping_rows <- function(grid) {
  rows <- list()
  for (alpha in grid$alpha) for (r in c(grid$r, Inf)) {
    marginal <- epsilon_from_r_marginal(r, alpha)
    rows[[length(rows) + 1]] <- data.frame(setting = "marginal", alpha, r,
      ct = NA_real_, epsilon = marginal,
      round_trip = r_from_epsilon_marginal(marginal, alpha))
    for (ct in grid$ct) {
      conditional <- epsilon_from_r_conditional(r, ct, alpha)
      rows[[length(rows) + 1]] <- data.frame(setting = "conditional", alpha, r,
        ct, epsilon = conditional,
        round_trip = r_from_epsilon_conditional(conditional, ct, alpha))
    }
  }
  do.call(rbind, rows)
}

expected_length_rows <- function(grid) {
  cases <- expand.grid(theta = grid$theta, r = grid$r, alpha = grid$alpha)
  values <- lapply(seq_len(nrow(cases)), function(i) {
    x <- cases[i, ]
    spec <- DirectedCI:::dp_marginal_regime_spec(x$r, x$alpha)
    breaks <- unlist(spec[c("c0", "c1", "c2", "c3", "c4")])
    dp <- expected_ci_length(x$theta,
      function(y) dp_marginal_ci(y, x$r, x$alpha), breaks)
    standard <- 2 * qnorm(1 - x$alpha / 2)
    data.frame(x, dp_length = dp, standard_length = standard,
               difference = dp - standard)
  })
  do.call(rbind, values)
}

by_threshold_rows <- function(grid) {
  rows <- list()
  for (alpha in grid$alpha) for (r in grid$r) for (ct in grid$ct) {
    conditional <- max(dp_conditional_ar(0, ct, r, alpha)$ar, na.rm = TRUE)
    t0 <- 2 * (1 - pnorm(ct))
    for (fraction in seq(t0, 1, length.out = 101)) {
      by_alpha <- alpha * fraction
      epsilon <- epsilon_from_r_marginal(r, by_alpha)
      marginal <- qnorm(1 - by_alpha + epsilon)
      rows[[length(rows) + 1]] <- data.frame(alpha, r, ct, t0, fraction,
        by_threshold = marginal, conditional_threshold = conditional,
        implication_holds = marginal <= conditional + 1e-8)
    }
  }
  do.call(rbind, rows)
}

write_theorem_audit <- function(output_dir, nesting, lengths, by) {
  worst <- lengths[which.max(lengths$difference), ]
  lines <- c(
    "# Numerical theorem audit", "",
    "Exact AR inversions have nominal probability. Two-bound DP outputs are convex hulls and can be conservative when the exact inversion is disconnected.", "",
    sprintf("Fixed-r marginal nesting failures: %d.", sum(!nesting$nested[nesting$rule == "fixed_r"])),
    sprintf("Fixed-epsilon marginal nesting failures: %d; BY compatibility is retained only on the tested domain when this count is zero.", sum(!nesting$nested[nesting$rule == "fixed_epsilon"])),
    sprintf("Largest sampled DP-minus-standard expected length over all theta: %.8f at theta=%.3f, r=%.3f, alpha=%.3f.", worst$difference, worst$theta, worst$r, worst$alpha),
    sprintf("Positive-theta expected-length violations above 1e-7: %d.", sum(lengths$difference[lengths$theta > 0] > 1e-7)),
    sprintf("BY-versus-conditional threshold implication failures: %d.", sum(!by$implication_holds)), "",
    "These are numerical falsification results for the normal model, not distribution-free proofs. Any theorem statement must be limited accordingly."
  )
  writeLines(lines, file.path(output_dir, "theorem_audit.md"))
}

run_validation <- function() {
  output_dir <- "validation/generated"
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  grid <- validation_grid()
  ar <- ar_probability_rows(grid)
  inversion <- inversion_rows()
  conditional_inversion <- conditional_inversion_rows()
  conditional_dp_regimes <- conditional_dp_regime_rows(grid)
  nesting <- nesting_rows(grid)
  conditional_nesting <- conditional_nesting_rows(grid)
  conditional_scan <- conditional_scan_rows(grid)
  mappings <- mapping_rows(grid)
  lengths <- expected_length_rows(grid)
  by <- by_threshold_rows(grid)
  write.csv(ar, file.path(output_dir, "ar_probability_validation.csv"), row.names = FALSE)
  write.csv(inversion, file.path(output_dir, "inversion_validation.csv"), row.names = FALSE)
  write.csv(conditional_inversion,
    file.path(output_dir, "conditional_inversion_validation.csv"), row.names = FALSE)
  write.csv(conditional_dp_regimes,
    file.path(output_dir, "dp_conditional_regime_validation.csv"), row.names = FALSE)
  write.csv(nesting, file.path(output_dir, "nesting_validation.csv"), row.names = FALSE)
  write.csv(conditional_nesting, file.path(output_dir, "conditional_nesting_validation.csv"), row.names = FALSE)
  write.csv(conditional_scan, file.path(output_dir, "conditional_boundary_scan.csv"), row.names = FALSE)
  write.csv(mappings, file.path(output_dir, "mapping_validation.csv"), row.names = FALSE)
  write.csv(lengths, file.path(output_dir, "expected_length_audit.csv"), row.names = FALSE)
  write.csv(by, file.path(output_dir, "by_threshold_audit.csv"), row.names = FALSE)
  defaults <- write_default_macros(output_dir)
  write.csv(defaults, file.path(output_dir, "default_mappings.csv"), row.names = FALSE)
  write_regime_outputs(output_dir)
  write_dp_conditional_regime_outputs(output_dir)
  write_mp_regime_outputs(output_dir)
  assets <- copy_manuscript_assets(output_dir)
  write.csv(assets, file.path(output_dir, "manuscript_assets.csv"), row.names = FALSE)
  registry <- write_registry(output_dir)
  write_theorem_audit(output_dir, nesting, lengths, by)
  stopifnot(max(ar$error) <= 1e-10, max(inversion$max_bound_error) <= 1e-6,
            max(conditional_inversion$max_bound_error) <= 1e-6,
            max(conditional_dp_regimes$max_bound_error) <= 1e-6,
            all(conditional_dp_regimes$topology_matches),
            all(nesting$nested[nesting$rule == "fixed_r"]), all(assets$copied),
            all(conditional_nesting$nested), all(is.na(conditional_scan$error)),
            all(file.exists(registry$produced_file)))
  invisible(list(ar = ar, inversion = inversion, nesting = nesting,
                 mappings = mappings, lengths = lengths, by = by,
                 conditional_dp_regimes = conditional_dp_regimes))
}

if (Sys.getenv("DIRECTEDCI_SKIP_AUTORUN") != "true") run_validation()

devtools::load_all(".")
library(ggplot2)

in_ci <- function(theta, ci) {
  !is.na(ci[1]) && !is.na(ci[2]) && theta >= ci[1] && theta <= ci[2]
}

# Exact inverse-CDF sampling from Y | |Y| > b, Y ~ N(mu, 1)
rtn_outer <- function(n, mu, b) {
  vapply(runif(n), quantile_tn_outer, numeric(1), mu = mu, b = b)
}

simulate_conditional_single_theta <- function(theta, K = 2000, alpha = 0.05,
                                               ct = qnorm(0.975), r = 1.3, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  # All K draws satisfy |y| > ct by construction — denominator is always K
  y_samples <- rtn_outer(K, mu = theta, b = ct)

  hits <- list(dp_pos = 0, dp_neg = 0, mp = 0, shortest = 0)

  for (i in seq_len(K)) {
    y <- y_samples[i]
    tryCatch({
      if (in_ci(theta, dp_conditional_ci(y, ct = ct, r = r, alpha = alpha)))
        hits$dp_pos <- hits$dp_pos + 1
    }, error = function(e) NULL)
    tryCatch({
      if (in_ci(theta, dn_conditional_ci(y, ct = ct, r = r, alpha = alpha)))
        hits$dp_neg <- hits$dp_neg + 1
    }, error = function(e) NULL)
    tryCatch({
      if (in_ci(theta, mp_conditional_ci(y, ct = ct, r = r, alpha = alpha)))
        hits$mp <- hits$mp + 1
    }, error = function(e) NULL)
    tryCatch({
      if (in_ci(theta, shortest_conditional_ci(y, ct = ct, alpha = alpha)))
        hits$shortest <- hits$shortest + 1
    }, error = function(e) NULL)
  }

  data.frame(
    theta = theta, K = K,
    dp_pos   = hits$dp_pos   / K,
    dp_neg   = hits$dp_neg   / K,
    mp       = hits$mp       / K,
    shortest = hits$shortest / K
  )
}

run_conditional_simulation <- function(theta_seq = seq(-3, 3, by = 0.2),
                                        K = 2000, alpha = 0.05,
                                        ct = qnorm(0.975), r = 1.3, seed = 12345) {
  cat("Running conditional coverage simulation (direct sampling from Y | |Y| > ct)...\n")
  results <- lapply(seq_along(theta_seq), function(i) {
    if (i %% 5 == 1)
      cat(sprintf("  theta = %.2f (%d/%d)\n", theta_seq[i], i, length(theta_seq)))
    simulate_conditional_single_theta(
      theta_seq[i], K = K, alpha = alpha, ct = ct, r = r, seed = seed + i
    )
  })
  do.call(rbind, results)
}

plot_conditional_coverage <- function(results, alpha = 0.05) {
  method_colors <- c("Unadjusted" = "#d7191c", "DP+" = "#2b83ba", "DP-" = "#1a5276", "MP" = "#abdda4")

  long <- data.frame(
    theta    = rep(results$theta, 4),
    method   = rep(c("DP+", "DP-", "MP", "Unadjusted"), each = nrow(results)),
    coverage = c(results$dp_pos, results$dp_neg, results$mp, results$shortest)
  )
  long$method <- factor(long$method, levels = c("Unadjusted", "DP+", "DP-", "MP"))

  ggplot(long, aes(x = theta, y = coverage, color = method)) +
    geom_line(linewidth = 0.8) +
    geom_hline(yintercept = 1 - alpha, linetype = "dashed", color = "black") +
    scale_color_manual(values = method_colors) +
    labs(
      title = "Conditional CI Coverage (direct sampling from Y | |Y| > ct)",
      x = expression(theta), y = "Empirical Coverage", color = "Method"
    ) +
    theme_bw() +
    theme(legend.position = "bottom") +
    ylim(c(min(0.85, min(long$coverage, na.rm = TRUE) - 0.02), 1))
}

# ── Parameters ────────────────────────────────────────────────────────────────
theta_seq <- seq(-3, 3, by = 0.2)
K         <- 500
alpha     <- 0.05
ct        <- qnorm(1 - alpha / 2)
r         <- 1.3

results <- run_conditional_simulation(theta_seq, K = K, alpha = alpha, ct = ct, r = r)
saveRDS(results, "simulations/coverage_conditional_results.rds")

p <- plot_conditional_coverage(results, alpha)
ggsave("simulations/coverage_conditional.png", p, width = 10, height = 6)
print(p)

cat("\n=== CONDITIONAL COVERAGE SUMMARY (should be >= ", 1 - alpha, ") ===\n", sep = "")
cat(sprintf("  Unadjusted: %.3f – %.3f\n", min(results$shortest), max(results$shortest)))
cat(sprintf("  DP+:        %.3f – %.3f\n", min(results$dp_pos),   max(results$dp_pos)))
cat(sprintf("  DP-:        %.3f – %.3f\n", min(results$dp_neg),   max(results$dp_neg)))
cat(sprintf("  MP:         %.3f – %.3f\n", min(results$mp),       max(results$mp)))

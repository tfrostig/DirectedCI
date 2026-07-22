## FCR / Conditional CI comparison simulation.
## Ported from PhD repo (fcr_conditional_comparision_simulation.R), now using
## the DirectedCI package wrappers instead of pre-package source files.
##
## Output:
##   simulation_result.csv (consumed by fcr_cond_compare_simulation_plots.R)

library(DirectedCI)
library(dplyr)
library(tidyr)
library(glue)


# ── Globals ───────────────────────────────────────────────────────────────────
n_iter <- if (exists("FIGURE_MODE") && FIGURE_MODE == "fast") 50 else 1000
alpha  <- 0.05
r_val  <- 1.3


# ── Data generation helpers ──────────────────────────────────────────────────
generate_ar <- function(rho, p) {
  outer(1:p, 1:p, function(x, y) rho^abs(x - y))
}

generate_mu <- function(snr, pi_1, p) {
  k       <- round(pi_1 * p)
  mu      <- rep(0, p)
  mu[1:k] <- snr
  mu
}

generate_data <- function(n, mu, cov_mat) {
  MASS::mvrnorm(n, mu, cov_mat)
}


# ── CI orchestration ─────────────────────────────────────────────────────────
generate_ci <- function(ys, type, ci_func) {
  cis <- t(vapply(ys, function(y) {
    tryCatch(ci_func(y), error = function(e) c(NA_real_, NA_real_))
  }, numeric(2)))
  data.frame(y = ys, lower = cis[, 1], upper = cis[, 2], type = type)
}

apply_marginal_conf <- function(x, mu, alpha, threshold) {
  mask        <- abs(x) > threshold
  selected_x  <- x[mask]
  selected_mu <- mu[mask]
  if (sum(mask) == 0) return(NULL)

  # BY adjustment (preserved from PhD version)
  alpha_corrected <- (sum(mask) / length(mask)) * alpha

  ci_mp <- generate_ci(selected_x, "MP (1.3)",
                       function(y) mp_marginal_ci(y, r = r_val, alpha = alpha_corrected)) |>
    mutate(mu = selected_mu)
  ci_pp <- generate_ci(selected_x, "PP (1.3)",
                       function(y) dp_marginal_ci(y, r_l = r_val, alpha = alpha_corrected)) |>
    mutate(mu = selected_mu)
  ci_st <- generate_ci(selected_x, "Shortest",
                       function(y) shortest_marginal_ci(y, alpha = alpha_corrected)) |>
    mutate(mu = selected_mu)

  bind_rows(ci_mp, ci_pp, ci_st)
}

apply_conditional_conf <- function(x, mu, alpha, threshold) {
  mask        <- abs(x) > threshold
  selected_x  <- x[mask]
  selected_mu <- mu[mask]
  if (sum(mask) == 0) return(NULL)

  ci_st <- generate_ci(selected_x, "Shortest",
                       function(y) shortest_conditional_ci(y, ct = threshold, alpha = alpha)) |>
    mutate(mu = selected_mu)
  ci_mp <- generate_ci(selected_x, "MP (1.3)",
                       function(y) mp_conditional_ci(y, ct = threshold, r = r_val, alpha = alpha)) |>
    mutate(mu = selected_mu)
  ci_pp <- generate_ci(selected_x, "PP (1.3)",
                       function(y) dp_conditional_ci(y, ct = threshold, r = r_val, alpha = alpha)) |>
    mutate(mu = selected_mu)

  bind_rows(ci_st, ci_mp, ci_pp)
}


# ── Metrics ──────────────────────────────────────────────────────────────────
compute_metrics <- function(cis) {
  if (is.null(cis)) {
    return(data.frame(
      type = c("MP (1.3)", "Shortest", "PP (1.3)"),
      FDP = 0, m = 0, v = 0, len = NA_real_,
      WSD = NA_real_, SSD = NA_real_, min_effect = NA_real_
    ))
  }
  cis |>
    group_by(type) |>
    summarise(
      FDP        = sum(mu < lower | upper < mu) / n(),
      m          = n(),
      v          = sum(mu < lower | upper < mu),
      len        = mean(upper - lower),
      WSD        = sum((mu > 0 & lower >= 0) | (mu < 0 & upper <= 0)) / sum(mu != 0),
      SSD        = sum((mu > 0 & lower > 0)  | (mu < 0 & upper < 0))  / sum(mu != 0),
      min_effect = mean((lower >= 0) * lower + (upper <= 0) * upper),
      .groups    = "drop"
    )
}

se <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) < 2) return(NA_real_)
  sd(x) / sqrt(length(x))
}

summarise_metrics <- function(per_replicate) {
  per_replicate |>
    group_by(type) |>
    summarise(
      mFCR          = sum(v, na.rm = TRUE) / sum(m, na.rm = TRUE),
      mFCR_se       = se(ifelse(m > 0, v / m, NA_real_)),
      FCR           = mean(FDP, na.rm = TRUE),
      FCR_se        = se(FDP),
      Length        = mean(len, na.rm = TRUE),
      Length_se     = se(len),
      WSD           = mean(WSD, na.rm = TRUE),
      WSD_se        = se(WSD),
      SSD           = mean(SSD, na.rm = TRUE),
      SSD_se        = se(SSD),
      min_effect    = mean(min_effect, na.rm = TRUE),
      min_effect_se = se(min_effect),
      .groups       = "drop"
    )
}

compute_cis_and_summarise <- function(marg_cis, conf_cis) {
  cond_summary <- lapply(conf_cis, compute_metrics) |>
    bind_rows() |>
    summarise_metrics() |>
    mutate(setting = "Conditional")

  marg_summary <- lapply(marg_cis, compute_metrics) |>
    bind_rows() |>
    summarise_metrics() |>
    mutate(setting = "BY Adjusted")

  bind_rows(cond_summary, marg_summary)
}


# ── Parameter grid ───────────────────────────────────────────────────────────
params <- expand_grid(
  p    = c(20, 50),
  pi_1 = c(0.05, 0.1, 0.2, 0.5),
  rho  = c(-0.7, 0, 0.7),
  snr  = c(-3, -1.5, -0.5, 0, 0.5, 1.5, 3),
  ct   = c(qnorm(0.975))
)


run_parameter_cell <- function(i) {
  p_i    <- as.numeric(params[i, "p"])
  pi_1_i <- as.numeric(params[i, "pi_1"])
  snr_i  <- as.numeric(params[i, "snr"])
  rho_i  <- as.numeric(params[i, "rho"])
  ct_i   <- as.numeric(params[i, "ct"])

  cov_ar <- generate_ar(rho_i, p_i)
  mu     <- generate_mu(snr_i, pi_1_i, p_i)
  x      <- generate_data(n_iter, mu, cov_ar)

  marg_cis <- apply(x, 1, apply_marginal_conf,
                    mu = mu, alpha = alpha, threshold = ct_i)
  conf_cis <- apply(x, 1, apply_conditional_conf,
                    mu = mu, alpha = alpha, threshold = ct_i)

  cell <- compute_cis_and_summarise(marg_cis, conf_cis) |>
    mutate(
      p     = p_i,
      pi_1  = pi_1_i,
      power = pnorm(abs(snr_i) - ct_i),
      snr   = snr_i,
      rho   = rho_i,
      ct    = ct_i
    )

  cell
}

RNGkind("L'Ecuyer-CMRG")
set.seed(20260722)
cores <- suppressWarnings(as.integer(Sys.getenv("DIRECTEDCI_CORES", "8")))
if (is.na(cores) || cores < 1) cores <- 1L
res_list <- parallel::mclapply(seq_len(nrow(params)), run_parameter_cell,
  mc.cores = cores, mc.preschedule = TRUE, mc.set.seed = TRUE)
full_result <- bind_rows(res_list)


# ── Rename type labels to match the plotter's color_vec ──────────────────────
full_result <- full_result |>
  mutate(type = case_when(
    type == "Shortest" ~ "Unadjusted",
    type == "PP (1.3)" ~ "DP+",
    type == "MP (1.3)" ~ "MP",
    TRUE               ~ type
  ))


# ── Save ─────────────────────────────────────────────────────────────────────
write.csv(full_result, "simulation_result.csv", row.names = FALSE)
cat("\nWrote simulation_result.csv with", nrow(full_result), "rows.\n")

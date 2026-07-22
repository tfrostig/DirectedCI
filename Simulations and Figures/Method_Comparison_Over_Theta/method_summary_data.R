## Method-comparison simulation: replicate-level CI metrics across θ.
## Saves long data + per-θ summary (mean ± SE) to RDS.
##
## Output: method_summary_results.rds (list with $replicates, $summary)

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../..")
  library(dplyr); library(tidyr)
})
source("../_shared/generate.R")

l_1_finder_right_of_crit <- getFromNamespace("l_1_finder_right_of_crit", "DirectedCI")

alpha <- 0.05
ct    <- 1.96
eps   <- 1e-16

if (FIGURE_MODE == "fast") {
  n_iter   <- 50
  mu_grid  <- seq(-3, 3, 0.5)
} else {
  n_iter   <- 1000
  mu_grid  <- seq(-4, 4, 0.05)
}

set.seed(12345)
mus_all <- rep(mu_grid, n_iter)
N       <- length(mus_all)

x  <- mus_all + rnorm(N)
ys <- vapply(mus_all,
             function(mu) quantile_tn_outer(runif(1), mu = mu, b = ct),
             numeric(1))

shortest_ar  <- shortest_conditional_ar(0, ct, alpha)
closed_mp_neg <- c(min(shortest_ar$ar, na.rm = TRUE),
                   l_1_finder_right_of_crit(0, 1.3, ct, alpha)[1])
closed_mp_pos <- sort(-closed_mp_neg)
closed_pp_neg <- c(-l_1_finder_right_of_crit(0, 1.3, ct, alpha)[2],
                   min(shortest_ar$ar, na.rm = TRUE))

ci_un_c <- generate_ci(ys, "Standard",
                       function(y) shortest_conditional_ci(y, ct = ct, alpha = alpha))
ci_mp_c <- generate_ci(ys, "MP",
                       function(y) mp_conditional_ci(y, ct = ct, r = 1.3, alpha = alpha)) %>%
  mutate(upper = ifelse(upper == 0 & !(y > closed_mp_neg[1] & y < closed_mp_neg[2]),
                        upper - eps, upper),
         lower = ifelse(lower == 0 & !(y > closed_mp_pos[1] & y < closed_mp_pos[2]),
                        lower + eps, lower))
ci_dp_c <- generate_ci(ys, "DP+",
                       function(y) dp_conditional_ci(y, ct = ct, r = 1.3, alpha = alpha)) %>%
  mutate(upper = ifelse(upper == 0 & !(y > closed_pp_neg[1] & y < closed_pp_neg[2]),
                        upper - eps, upper),
         lower = ifelse(lower == 0, lower + eps, lower))

ci_un_m <- generate_ci(x, "Standard",
                       function(mu) c(mu + qnorm(alpha / 2), mu - qnorm(alpha / 2)))
ci_mp_m <- generate_ci(x, "MP",
                       function(mu) mp_marginal_ci(mu, r = 1.3, alpha = alpha))
ci_dp_m <- generate_ci(x, "DP+",
                       function(mu) dp_marginal_ci(mu, r_l = 1.3, alpha = alpha))

attach_mus <- function(ci_df, mus_vec, setting) {
  ci_df %>% rename(Y = y) %>% mutate(Mus = mus_vec, setting = setting)
}

cond_cis <- bind_rows(
  attach_mus(ci_un_c, mus_all, "Conditional"),
  attach_mus(ci_mp_c, mus_all, "Conditional"),
  attach_mus(ci_dp_c, mus_all, "Conditional")
)
marg_cis <- bind_rows(
  attach_mus(ci_un_m, mus_all, "Marginal"),
  attach_mus(ci_mp_m, mus_all, "Marginal"),
  attach_mus(ci_dp_m, mus_all, "Marginal")
)
all_cis  <- bind_rows(marg_cis, cond_cis)

# Per-replicate metrics
metrics <- all_cis %>%
  mutate(
    WSD              = (upper <= 0 & Mus < 0) | (lower >= 0 & Mus > 0),
    length           = upper - lower,
    minimal_effect   = (lower > 0) * lower + (upper < 0) * upper
  ) %>%
  pivot_longer(cols = c(WSD, length, minimal_effect),
               names_to = "metric", values_to = "value") %>%
  mutate(metric_label = case_when(
    metric == "WSD"            ~ "Probability of Sign Determination",
    metric == "length"         ~ "Length",
    metric == "minimal_effect" ~ "Minimal Effect Estimate"
  ))

summary_df <- metrics %>%
  group_by(Mus, metric_label, type, setting) %>%
  summarise(
    mean_v = mean(value, na.rm = TRUE),
    se_v   = sd(value,   na.rm = TRUE) / sqrt(sum(!is.na(value))),
    .groups = "drop"
  )

saveRDS(list(replicates = metrics, summary = summary_df),
        "method_summary_results.rds")
cat("Wrote method_summary_results.rds  (FIGURE_MODE=", FIGURE_MODE,
    ", n_iter=", n_iter, ", n_grid=", length(mu_grid), ")\n", sep = "")

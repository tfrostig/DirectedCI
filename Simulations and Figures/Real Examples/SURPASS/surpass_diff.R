## SURPASS-CVOT — difference endpoints, two-facet forest plot mirroring the
## ratio-endpoints layout. Adjustment uses m=13 total endpoints (ratio + diff)
## with R=8 selected across both, so by_alpha = 8/13 * 0.05.  The conditional
## CIs do not depend on m / R.
## Output: surpass_diff_forest.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../../..")
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")

diff_endpoints <- data.frame(
  name        = c("HbA1c Change (36 mo)", "Body Weight Change (36 mo)",
                  "Triglycerides Change (24 mo)", "Systolic BP Change (36 mo)",
                  "eGFR Change (36 mo)",  "LDL Cholesterol Change (24 mo)"),
  estimate    = c(-0.78, -6.8, -15.6, -2.1, 3.17, 1.3),
  CI_lower    = c(-0.84, -7.1, -16.9, -2.6, 2.09, -0.2),
  CI_upper    = c(-0.72, -6.5, -14.3, -1.5, 4.26, 2.8),
  pref_neg    = c(TRUE,  TRUE, TRUE,  TRUE, FALSE, TRUE),
  stringsAsFactors = FALSE
)
diff_endpoints$SE     <- (diff_endpoints$CI_upper - diff_endpoints$CI_lower) / (2 * qnorm(0.975))
diff_endpoints$z_stat <- diff_endpoints$estimate / diff_endpoints$SE

alpha    <- 0.05
ct       <- qnorm(1 - alpha / 2)
m        <- 13            # total endpoints across ratio + difference
R        <- 8             # total selected across ratio + difference
by_alpha <- (R / m) * alpha
r        <- 1.3

sel <- diff_endpoints[abs(diff_endpoints$z_stat) > ct, ]

safe_ci <- function(expr) tryCatch(expr, error = function(e) c(NA_real_, NA_real_))

rows <- list()
for (i in seq_len(nrow(sel))) {
  z   <- sel$z_stat[i]
  se  <- sel$SE[i]
  est <- sel$estimate[i]
  nm  <- sel$name[i]

  # Direction-dependent DP family (uses each endpoint's own preferred direction)
  if (sel$pref_neg[i]) {
    by_dp <- safe_ci(dn_marginal_ci(z,    r_l = r, alpha = by_alpha))
    cd_dp <- safe_ci(dn_conditional_ci(z, r   = r, ct = ct, alpha = alpha))
  } else {
    by_dp <- safe_ci(dp_marginal_ci(z,    r_l = r, alpha = by_alpha))
    cd_dp <- safe_ci(dp_conditional_ci(z, r   = r, ct = ct, alpha = alpha))
  }
  by_st <- safe_ci(shortest_marginal_ci(z, alpha = by_alpha))
  by_mp <- safe_ci(mp_marginal_ci(z, r = r, alpha = by_alpha))
  cd_st <- safe_ci(shortest_conditional_ci(z, ct = ct, alpha = alpha))
  cd_mp <- safe_ci(mp_conditional_ci(z, ct = ct, r = r, alpha = alpha))

  add <- function(setting, family, lwr, upr) {
    data.frame(label = nm, mean_z = z, se = se, est = est,
               setting = setting, family = family,
               lower = lwr, upper = upr, stringsAsFactors = FALSE)
  }
  rows[[i]] <- bind_rows(
    add("BY Adjusted CIs", "Standard", by_st[1], by_st[2]),
    add("BY Adjusted CIs", "MP",       by_mp[1], by_mp[2]),
    add("BY Adjusted CIs", "DP",       by_dp[1], by_dp[2]),
    add("Conditional CIs", "Standard", cd_st[1], cd_st[2]),
    add("Conditional CIs", "MP",       cd_mp[1], cd_mp[2]),
    add("Conditional CIs", "DP",       cd_dp[1], cd_dp[2])
  )
}

ci_long <- bind_rows(rows) %>%
  mutate(
    x    = mean_z * se,
    xmin = lower  * se,
    xmax = upper  * se,
    label = factor(label, levels = sel$name[order(sel$estimate)])
  )

p <- forest_two_facet(ci_long, dp_label = "DP",
                      ref_line = 0,
                      x_label  = "Estimate (endpoint-specific units)")

ggsave("surpass_diff_forest.pdf", p, height = 6, width = 12)
cat("Wrote surpass_diff_forest.pdf\n")

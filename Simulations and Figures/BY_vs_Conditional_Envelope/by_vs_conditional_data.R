## Compute CIs across the y grid at discrete BY-adjusted proportions and
## conditional methods. Caches the result as RDS so the plot script can iterate.
##
## Output: by_vs_conditional_cis.rds

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../..")
  library(dplyr)
})
source("../_shared/generate.R")

alpha <- 0.05
ct    <- qnorm(1 - alpha / 2)
prop  <- c(1, 0.5, 0.25, 0.05, 0.01)

if (FIGURE_MODE == "fast") {
  ys <- seq(-6, 6, 0.2)
} else {
  ys <- seq(-8, 8, 0.02)
}
ys <- ys[abs(ys) > ct]

# ── BY-Adjusted CIs at each discrete proportion ──────────────────────────────
result <- list()
for (i in seq_along(prop)) {
  p <- prop[i]
  fcr_un <- generate_ci(ys, "BY Unadjusted",
                        function(y) shortest_marginal_ci(y, alpha = p * alpha)) %>%
    mutate(Proportion = paste0(p * 100, "%"), setting = "Unadjusted")
  fcr_dp <- generate_ci(ys, "BY DP+",
                        function(y) dp_marginal_ci(y, r_l = 1.3, alpha = p * alpha)) %>%
    mutate(Proportion = paste0(p * 100, "%"), setting = "Sign Preference")
  result[[i]] <- bind_rows(fcr_un, fcr_dp)
}

# ── Conditional CIs ──────────────────────────────────────────────────────────
ci_dp_cond <- generate_ci(ys, "Conditional DP+",
                          function(y) dp_conditional_ci(y, ct = ct, r = 1.3, alpha = alpha)) %>%
  mutate(Proportion = "Conditional", setting = "Sign Preference")
ci_un_cond <- generate_ci(ys, "Conditional Unadjusted",
                          function(y) shortest_conditional_ci(y, ct = ct, alpha = alpha)) %>%
  mutate(Proportion = "Conditional", setting = "Unadjusted")

all_cis <- bind_rows(result, ci_dp_cond, ci_un_cond) %>%
  mutate(
    Proportion = factor(Proportion,
                        levels = c("100%", "50%", "25%", "5%", "1%", "Conditional")),
    Comparison = ifelse(y > 0, "Y > 0", "Y < 0")
  )

saveRDS(all_cis, "by_vs_conditional_cis.rds")
cat("Wrote by_vs_conditional_cis.rds  (FIGURE_MODE=", FIGURE_MODE,
    ", rows=", nrow(all_cis), ")\n", sep = "")

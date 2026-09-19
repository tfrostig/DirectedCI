## SURPASS-CVOT — ratio endpoints (HR), GWAS-style two-facet forest plot.
## Adjustment uses the joint family of 12 secondary ratio and difference endpoints,
## with 8 selected across both endpoint types.
## Output: surpass_forest.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  library(DirectedCI)
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")

ratio <- read.csv(
  "../../../reproducibility/data/surpass_cvot_ratio_endpoints.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)
ratio$log_HR <- log(ratio$HR)
ratio$SE     <- (log(ratio$CI_upper) - log(ratio$CI_lower)) / (2 * qnorm(0.975))
ratio$z_stat <- ratio$log_HR / ratio$SE

alpha    <- 0.05
ct       <- qnorm(1 - alpha / 2)
m        <- 12
R        <- 8
sel      <- ratio[abs(ratio$z_stat) > ct, ]
label_order <- sel$name[order(sel$HR)]

ci_long <- compute_two_facet_long(
  estimates = sel$log_HR, ses = sel$SE, labels = sel$name,
  m = m, alpha = alpha, direction = "negative", r = 1.3, ct = ct, k = R
) %>%
  mutate(
    x    = exp(mean_z * se),
    xmin = exp(lower  * se),
    xmax = exp(upper  * se),
    label = factor(label, levels = label_order)
  )

p <- forest_two_facet(ci_long, dp_label = "DP-",
                      ref_line = 1,
                      x_label  = "Hazard Ratio",
                      x_trans  = "log",
                      x_breaks = c(0.5, 0.7, 0.85, 1, 1.15))

ggsave("surpass_forest.pdf", p, height = 6, width = 11)
cat("Wrote surpass_forest.pdf\n")

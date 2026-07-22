## SURPASS-CVOT — ratio endpoints (HR), GWAS-style two-facet forest plot.
## Output: surpass_forest.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../../..")
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")

ratio <- data.frame(
  name     = c("MACE-3 (Primary)", "CV Death", "Myocardial Infarction", "Stroke",
               "All-Cause Death", "4-Point MACE", "CV Death or HF Hosp"),
  HR       = c(0.92, 0.89, 0.86, 0.91, 0.84, 0.88, 0.91),
  CI_lower = c(0.83, 0.77, 0.74, 0.76, 0.75, 0.81, 0.81),
  CI_upper = c(1.01, 1.02, 1.00, 1.09, 0.94, 0.96, 1.03),
  stringsAsFactors = FALSE
)
ratio$log_HR <- log(ratio$HR)
ratio$SE     <- (log(ratio$CI_upper) - log(ratio$CI_lower)) / (2 * qnorm(0.975))
ratio$z_stat <- ratio$log_HR / ratio$SE

alpha    <- 0.05
ct       <- qnorm(1 - alpha / 2)
m        <- nrow(ratio)
sel      <- ratio[abs(ratio$z_stat) > ct, ]
R        <- nrow(sel)
label_order <- sel$name[order(sel$HR)]

ci_long <- compute_two_facet_long(
  estimates = sel$log_HR, ses = sel$SE, labels = sel$name,
  m = m, alpha = alpha, direction = "negative", r = 1.3, ct = ct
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

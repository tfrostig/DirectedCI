## Manson §5.2 — Two-facet forest plot for the R selected endpoints, GWAS-style.
## Output: manson_fcr_and_conditional.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  library(DirectedCI)
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")
source("manson_data.R")

dat   <- manson_data()
m     <- nrow(dat)
alpha <- 0.05
ct    <- qnorm(1 - alpha / 2)
sel_dat <- dat[abs(dat$z_stat) > ct, ]
R       <- nrow(sel_dat)
label_order <- sel_dat$name[order(sel_dat$y)]

ci_long <- compute_two_facet_long(
  estimates = sel_dat$log_HR, ses = sel_dat$SE, labels = sel_dat$name,
  m = m, alpha = alpha, direction = "negative", r = 1.3, ct = ct
) %>%
  mutate(
    x    = exp(mean_z * se),
    xmin = exp(lower  * se),
    xmax = exp(upper  * se),
    label = factor(label, levels = label_order)
  )

write.csv(ci_long, "vital_intervals.csv", row.names = FALSE)

p <- forest_two_facet(ci_long, dp_label = "DP-",
                      ref_line = 1,
                      x_label  = "Hazard Ratio",
                      x_breaks = seq(0.2, 1.4, 0.2))

ggsave("manson_fcr_and_conditional.pdf", p, height = 6, width = 11)
cat("Wrote manson_fcr_and_conditional.pdf\n")

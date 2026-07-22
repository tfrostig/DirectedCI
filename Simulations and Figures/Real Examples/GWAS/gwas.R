## GWAS — discovery & replication of loci for sudden cardiac arrest in CAD.
## Two-facet forest plot (BY Adjusted | Conditional), 3 methods per facet
## (Standard / MP / DP+) coloured by family. Output: gwas_example.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../../..")
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")

raw <- read.csv("gwas_heart.csv", stringsAsFactors = FALSE)
dat <- raw %>%
  mutate(
    log_OR    = log(OR),
    log_lower = log(Lowerbound),
    log_upper = log(Upperbound),
    SE        = (log_upper - log_lower) / (2 * qnorm(0.975)),
    z_stat    = log_OR / SE
  )

alpha <- 0.05
m     <- 319222
k     <- nrow(dat)
ct    <- qnorm(1 - alpha / m)

ci_long <- compute_two_facet_long(
  estimates = dat$log_OR, ses = dat$SE, labels = dat$rsID,
  m = m, alpha = alpha, direction = "positive", r = 1.3, ct = ct
) %>%
  mutate(
    x    = mean_z * se,
    xmin = lower  * se,
    xmax = upper  * se,
    label = factor(label, levels = dat$rsID[order(dat$z_stat)])
  )

p <- forest_two_facet(ci_long, dp_label = "DP+",
                      ref_line = 0,
                      x_label  = "Log(OR) of sudden cardiac arrest")

ggsave("gwas_example.pdf", p, height = 7, width = 11)
cat("Wrote gwas_example.pdf\n")

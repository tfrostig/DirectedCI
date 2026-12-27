suppressMessages({
  library(DirectedCI)
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")
source("surpass_data.R", local = TRUE)
ci_long <- surpass_results(TRUE)

p <- forest_two_facet(ci_long, dp_label = "DP-",
                      ref_line = 1,
                      x_label  = "Hazard Ratio",
                      x_trans  = "log",
                      x_breaks = c(0.5, 0.7, 0.85, 1, 1.15))

ggsave("surpass_forest.pdf", p, height = 6, width = 11)
cat("Wrote surpass_forest.pdf\n")

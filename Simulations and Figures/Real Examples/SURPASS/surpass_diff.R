suppressMessages({
  library(DirectedCI)
  library(dplyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("../../_shared/forest_plot.R")
source("surpass_data.R", local = TRUE)
ci_long <- surpass_results(FALSE)

p <- forest_two_facet(ci_long, dp_label = "DP",
                      ref_line = 0,
                      x_label  = "Estimate (endpoint-specific units)")

ggsave("surpass_diff_forest.pdf", p, height = 6, width = 12)
cat("Wrote surpass_diff_forest.pdf\n")

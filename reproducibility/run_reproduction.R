args <- commandArgs(trailingOnly = TRUE)
figure_mode <- if (length(args) >= 1L) args[[1L]] else "fast"
stage <- if (length(args) >= 2L) args[[2L]] else "all"

if (!file.exists("DESCRIPTION")) {
  stop("Run this script from the DirectedCI repository root.")
}
if (!figure_mode %in% c("fast", "slow")) {
  stop("Figure mode must be 'fast' or 'slow'.")
}
if (!stage %in% c("all", "sim", "plot")) {
  stop("Stage must be 'all', 'sim', or 'plot'.")
}
if (!requireNamespace("DirectedCI", quietly = TRUE)) {
  stop("Install the local DirectedCI package before running this workflow.")
}

FIGURE_MODE <- figure_mode
STAGE <- stage
source(file.path("Simulations and Figures", "run_all.R"), local = globalenv())

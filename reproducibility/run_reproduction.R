args <- commandArgs(trailingOnly = TRUE)
figure_mode <- if (length(args) >= 1L) args[[1L]] else "slow"
stage <- if (length(args) >= 2L) args[[2L]] else "plot"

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

if (packageVersion("DirectedCI") != package_version(read.dcf("DESCRIPTION")[1L, "Version"])) {
  stop("Reinstall DirectedCI from this checkout before running the analyses.")
}

FIGURE_MODE <- figure_mode
STAGE <- stage
if (figure_mode == "fast" && stage != "plot") {
  scratch <- file.path("tmp", "fast-reproduction")
  dir.create(scratch, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(c("Simulations and Figures", "reproducibility"), scratch,
                      recursive = TRUE, overwrite = TRUE))
  setwd(scratch)
  message("Fast test outputs isolated in ", getwd())
}
source(file.path("Simulations and Figures", "run_all.R"), local = globalenv())

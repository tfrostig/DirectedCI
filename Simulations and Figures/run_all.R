## Orchestrator — runs every per-figure script in order.
##
## Globals (set BEFORE sourcing this file):
##   FIGURE_MODE  "fast" | "slow" (default)   — fast mode shrinks heavy sims
##   STAGE        "all"            | "sim"    — run only data/sim scripts
##                                | "plot" (default) — run only plot scripts (uses cached RDS)
##
## Usage from package root:
##   source("Simulations and Figures/run_all.R")
##   STAGE <- "plot"; source("Simulations and Figures/run_all.R")
##
## CLI:
##   Rscript reproducibility/run_reproduction.R fast all

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"
if (!exists("STAGE"))       STAGE       <- "plot"
stopifnot(STAGE %in% c("all", "sim", "plot"))

# stage = "sim"  → script runs simulation, writes RDS/CSV
# stage = "plot" → script reads RDS/CSV, renders PDF
# stage = "both" → single script that does everything (no caching)
scripts <- list(
  list(folder = "Explanatory",                  file = "01_explained_ci.R",                stage = "both"),
  list(folder = "Explanatory",                  file = "02_ar_ci_all.R",                   stage = "both"),
  list(folder = "Explanatory",                  file = "03_determining_r_l.R",             stage = "both"),
  list(folder = "Explanatory",                  file = "04_equivariant_vs_non_equivariant.R", stage = "both"),
  list(folder = "Explanatory",                  file = "05_diff_dp_vs_quantile.R",         stage = "both"),
  list(folder = "Explanatory",                  file = "07_one_sided_selection.R",     stage = "both"),
  list(folder = "Method_Comparison_Over_Theta", file = "method_summary_data.R",            stage = "sim"),
  list(folder = "Method_Comparison_Over_Theta", file = "method_summary_plot.R",            stage = "plot"),
  list(folder = "BY_vs_Conditional_Envelope",   file = "by_vs_conditional_data.R",         stage = "sim"),
  list(folder = "BY_vs_Conditional_Envelope",   file = "by_vs_conditional_plot.R",         stage = "plot"),
  list(folder = "FCR_Conditional_Comparision",  file = "fcr_simulation.R",                 stage = "sim"),
  list(folder = "FCR_Conditional_Comparision",  file = "fcr_cond_compare_simulation_plots.R", stage = "plot"),
  list(folder = "Explanatory",                  file = "06_fcr_cond_len_min_effect.R",     stage = "plot"),
  list(folder = "Real Examples/Manson",         file = "01_by_adjusted.R",                 stage = "both"),
  list(folder = "Real Examples/Manson",         file = "02_fcr_and_conditional.R",         stage = "both"),
  list(folder = "Real Examples/SURPASS",        file = "surpass.R",                        stage = "both"),
  list(folder = "Real Examples/SURPASS",        file = "surpass_diff.R",                   stage = "both"),
  list(folder = "Real Examples/GWAS",           file = "gwas.R",                           stage = "both")
)

# Filter by selected STAGE
should_run <- function(script_stage, requested) {
  if (requested == "all")  return(TRUE)
  if (requested == "sim")  return(script_stage %in% c("sim",  "both"))
  if (requested == "plot") return(script_stage %in% c("plot", "both"))
  FALSE
}
if (FIGURE_MODE=="slow" && STAGE %in% c("all","sim")) {
  source("reproducibility/full/production.R",chdir=TRUE,local=new.env())
  scripts <- Filter(function(s) !s$file %in% c("fcr_simulation.R","method_summary_data.R"),scripts)
}
to_run <- Filter(function(s) should_run(s$stage, STAGE), scripts)

base_dir <- "Simulations and Figures"
results  <- data.frame(folder = character(), file = character(),
                       stage = character(), status = character(),
                       elapsed_s = numeric(), stringsAsFactors = FALSE)

orig_wd <- getwd()
on.exit(setwd(orig_wd), add = TRUE)

cat("==== run_all.R | FIGURE_MODE=", FIGURE_MODE, " | STAGE=", STAGE,
    " | scripts=", length(to_run), " ====\n", sep = "")

for (s in to_run) {
  script_dir  <- file.path(base_dir, s$folder)
  cat(sprintf("\n>>> [%s] %s/%s\n", s$stage, s$folder, s$file))

  setwd(file.path(orig_wd, script_dir))
  t0 <- Sys.time()
  status <- tryCatch({
    source(s$file, local = new.env(parent = globalenv()))
    "ok"
  }, error = function(e) {
    cat("    !! FAILED:", conditionMessage(e), "\n")
    "fail"
  })
  elapsed <- as.numeric(Sys.time() - t0, units = "secs")
  setwd(orig_wd)

  results <- rbind(results, data.frame(
    folder = s$folder, file = s$file, stage = s$stage,
    status = status, elapsed_s = round(elapsed, 1),
    stringsAsFactors = FALSE
  ))
}

cat("\n==== Summary ====\n")
print(results, row.names = FALSE)
cat(sprintf("\nTotal: %.1f s (%d ok, %d fail)\n",
            sum(results$elapsed_s),
            sum(results$status == "ok"),
            sum(results$status == "fail")))

manifest_dir <- file.path(orig_wd, "validation", "generated")
dir.create(manifest_dir, recursive = TRUE, showWarnings = FALSE)
result_file <- if (STAGE == "all") {
  "reproduction_results.csv"
} else {
  paste0("reproduction_results_", STAGE, ".csv")
}
write.csv(results, file.path(manifest_dir, result_file),
          row.names = FALSE)
if (any(results$status == "fail")) {
  stop("One or more canonical reproduction scripts failed.")
}

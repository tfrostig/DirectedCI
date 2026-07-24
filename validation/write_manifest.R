sha256_file <- function(path) {
  output <- system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE)
  sub(" .*", "", output)
}

tracked_outputs <- function() {
  patterns <- c("\\.csv$", "\\.rds$", "\\.pdf$", "\\.png$", "\\.tex$", "\\.md$")
  roots <- c("validation/generated", "Simulations and Figures")
  files <- unlist(lapply(roots, list.files, recursive = TRUE, full.names = TRUE))
  selected <- grepl(paste(patterns, collapse = "|"), files) & file.exists(files)
  files[selected & basename(files) != "checksums.csv"]
}

write_checksums <- function(output_dir) {
  files <- sort(unique(c("DirectedCI_0.3.0.tar.gz", "renv.lock", tracked_outputs())))
  checksums <- data.frame(file = files,
    sha256 = vapply(files, sha256_file, character(1)))
  write.csv(checksums, file.path(output_dir, "checksums.csv"), row.names = FALSE)
  checksums
}

git_value <- function(args) {
  paste(system2("git", args, stdout = TRUE), collapse = "\n")
}

write_run_manifest <- function(output_dir, checksums) {
  session <- sub("[[:space:]]+$", "", capture.output(sessionInfo()))
  lines <- c(
    paste("generated_at_utc:", format(Sys.time(), tz = "UTC", usetz = TRUE)),
    paste("git_sha:", git_value("rev-parse HEAD")),
    paste("git_status_dirty:", nzchar(git_value(c("status", "--porcelain")))),
    paste("package_tarball_sha256:", checksums$sha256[checksums$file == "DirectedCI_0.3.0.tar.gz"]),
    paste("renv_lock_sha256:", checksums$sha256[checksums$file == "renv.lock"]),
    "seeds: method=12345; fcr=20260722",
    "validation_grid: theta=-8:8 by 0.5; r=1,1.1,1.3,1.5,2; alpha=.01,.025,.05,.10; ct=qnorm(.95),qnorm(.975),3",
    paste("output_count:", nrow(checksums)),
    "session_info:", ifelse(nzchar(session), paste0("  ", session), "")
  )
  writeLines(lines, file.path(output_dir, "run_manifest.txt"))
}

output_dir <- "validation/generated"
checksums <- write_checksums(output_dir)
write_run_manifest(output_dir, checksums)

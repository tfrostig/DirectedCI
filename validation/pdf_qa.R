pdf_metadata <- function(path) {
  info <- system2("pdfinfo", shQuote(path), stdout = TRUE, stderr = FALSE)
  field <- function(name) sub(paste0("^", name, ":\\s*"), "",
    info[grepl(paste0("^", name, ":"), info)][1])
  text <- system2("pdftotext", c(shQuote(path), "-"), stdout = TRUE,
                  stderr = FALSE)
  data.frame(file = path, pages = as.integer(field("Pages")),
    page_size = field("Page size"), text_characters = nchar(paste(text, collapse = "")),
    suspicious_nonfinite = any(grepl("(^|[^A-Za-z])(NaN|Inf)([^A-Za-z]|$)", text)))
}

find_pdfs <- function() {
  roots <- c("Simulations and Figures", "validation/generated/manuscript_assets")
  sort(unique(unlist(lapply(roots, list.files, pattern = "\\.pdf$",
                            recursive = TRUE, full.names = TRUE))))
}

rasterize_samples <- function(output_dir) {
  samples <- c(
    "Simulations and Figures/Explanatory/ar_ci_all.pdf",
    "Simulations and Figures/Method_Comparison_Over_Theta/simulation_summary_result.pdf",
    "Simulations and Figures/FCR_Conditional_Comparision/fcr_cond_compare_combined.pdf",
    "Simulations and Figures/Real Examples/SURPASS/surpass_forest.pdf"
  )
  raster_dir <- file.path(output_dir, "pdf_rasters")
  dir.create(raster_dir, recursive = TRUE, showWarnings = FALSE)
  vapply(samples, function(path) {
    target <- file.path(raster_dir, tools::file_path_sans_ext(basename(path)))
    status <- system2("pdftoppm", c("-f", "1", "-singlefile", "-png",
      "-r", "120", shQuote(path), shQuote(target)), stderr = FALSE)
    status == 0 && file.exists(paste0(target, ".png"))
  }, logical(1))
}

output_dir <- "validation/generated"
qa <- do.call(rbind, lapply(find_pdfs(), pdf_metadata))
write.csv(qa, file.path(output_dir, "pdf_qa.csv"), row.names = FALSE)
stopifnot(all(qa$pages >= 1), all(qa$text_characters > 0),
          !any(qa$suspicious_nonfinite), all(rasterize_samples(output_dir)))

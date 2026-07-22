.directedci_cache <- new.env(parent = emptyenv())

cache_key <- function(...) {
  paste(vapply(list(...), function(x) format(x, digits = 17), character(1)),
        collapse = ":")
}

cached_spec <- function(namespace, key, builder) {
  full_key <- paste(namespace, key, sep = ":")
  if (!exists(full_key, envir = .directedci_cache, inherits = FALSE)) {
    assign(full_key, builder(), envir = .directedci_cache)
  }
  get(full_key, envir = .directedci_cache, inherits = FALSE)
}

summary_pair <- function(x) {
  valid <- x[is.finite(x)]
  if (!length(valid)) return(c(NA_real_, NA_real_))
  c(mean(valid), sd(valid) / sqrt(length(valid)))
}

summarise_draws <- function(d, ci, counts) {
  n_iter <- length(counts)
  scores <- interval_scores(ci, d$mu)
  total <- function(x) as.numeric(rowsum(matrix(x * 1, ncol = 1), d$rep))
  nonnull <- total(d$mu != 0)
  m <- counts[counts > 0]
  v <- numeric(n_iter)
  v[counts > 0] <- total(scores$miss)
  ratio <- sum(v) / sum(counts)
  ratio_se <- sd(v - ratio * counts) / (sqrt(n_iter) * mean(counts))
  metrics <- c(ratio, ratio_se, summary_pair(v / pmax(counts, 1)),
               summary_pair(total(scores$len) / m), summary_pair(total(scores$weak) / nonnull),
               summary_pair(total(scores$strict) / nonnull), summary_pair(total(scores$minimum) / m))
  names(metrics) <- as.vector(rbind(c("mFCR", "FCR", "Length", "WSD", "SSD", "min_effect"),
    paste0(c("mFCR", "FCR", "Length", "WSD", "SSD", "min_effect"), "_se")))
  as.data.frame(as.list(metrics))
}

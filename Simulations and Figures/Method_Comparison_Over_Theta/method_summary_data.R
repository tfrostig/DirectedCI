if (!exists("FIGURE_MODE") || FIGURE_MODE != "fast") {
  stop("For full simulations run Rscript reproducibility/run_reproduction.R slow all from the project root.")
}
library(DirectedCI)
library(dplyr)
source("../_shared/interval_metrics.R", local = TRUE)
fast <- exists("FIGURE_MODE") && FIGURE_MODE == "fast"
n_iter <- 50L
mu_grid <- if (fast) seq(-3, 3, 0.5) else seq(-4, 4, 0.05)
ct <- 1.96
alpha <- 0.05
set.seed(12345)
mus <- rep(mu_grid, n_iter)
x <- mus + rnorm(length(mus))
ys <- vapply(mus, function(mu) quantile_tn_outer(runif(1), mu = mu, b = ct), numeric(1))

run_chunk <- function(index) {
  mu <- mus[index]
  evaluate <- function(method, conditional) {
    y <- if (conditional) ys[index] else x[index]
    ci <- interval_batch(y, alpha, method, if (conditional) ct)
    s <- interval_scores(ci, mu)
    data.frame(Mus = mu, Y = y, type = method, ci,
               setting = if (conditional) "Conditional" else "Marginal",
               WSD = as.numeric(s$weak), SSD = as.numeric(s$strict),
               length = s$len, minimal_effect = s$minimum, missed = s$miss)
  }
  run_method <- function(method) rbind(evaluate(method, FALSE), evaluate(method, TRUE))
  result <- do.call(rbind, lapply(c("Standard", "MP", "DP+"), run_method))
  message("Completed through observation ", max(index))
  result
}

indices <- seq_along(mus)
replicates <- compute_batches(split(indices, ceiling(indices / 2000)), run_chunk)
stopifnot(nrow(replicates) == length(mus) * 6, !anyNA(replicates))
replicates[replicates$Mus == 0, c("WSD", "SSD")] <- NA_real_
summary_df <- replicates |>
  tidyr::pivot_longer(c(WSD, SSD, length, minimal_effect), names_to = "metric") |>
  filter(is.finite(value)) |>
  mutate(metric_label = recode(metric, WSD = "Probability of Sign Determination",
                               SSD = "Strict Sign Determination", length = "Length",
                               minimal_effect = "Minimal Effect Estimate")) |>
  group_by(Mus, metric_label, type, setting) |>
  summarise(mean_v = mean(value), se_v = sd(value) / sqrt(n()), .groups = "drop")
saveRDS(list(replicates = replicates, summary = summary_df), "method_summary_results.rds")

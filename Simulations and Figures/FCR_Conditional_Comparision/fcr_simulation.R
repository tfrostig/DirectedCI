if (!exists("FIGURE_MODE") || FIGURE_MODE != "fast") {
  stop("For full simulations run Rscript reproducibility/run_reproduction.R slow all from the project root.")
}
library(DirectedCI)
source("../_shared/interval_metrics.R", local = TRUE)
n_iter <- 50L
alpha <- 0.05
params <- tidyr::expand_grid(
  p = c(20, 50), pi_1 = c(0.05, 0.1, 0.2, 0.5), rho = c(-0.7, 0, 0.7),
  snr = c(-3, -1.5, -0.5, 0, 0.5, 1.5, 3), ct = qnorm(0.975)
)

simulate_draws <- function(par) {
  p <- par$p
  mu <- numeric(p)
  mu[seq_len(round(par$pi_1 * p))] <- par$snr
  sigma <- outer(seq_len(p), seq_len(p), function(i, j) par$rho ^ abs(i - j))
  x <- MASS::mvrnorm(n_iter, mu, sigma)
  selected <- which(abs(x) > par$ct, arr.ind = TRUE)
  data.frame(rep = selected[, 1], mu = mu[selected[, 2]], y = x[selected])
}

release_draws <- function() {
  RNGkind("L'Ecuyer-CMRG")
  set.seed(20260722)
  draws <- vector("list", nrow(params))
  seed <- .Random.seed
  # Preserve the eight original random streams regardless of worker count.
  for (k in seq_len(8)) {
    seed <- parallel::nextRNGStream(seed)
    assign(".Random.seed", seed, envir = .GlobalEnv)
    for (i in seq(k, nrow(params), by = 8)) draws[[i]] <- simulate_draws(params[i, ])
  }
  draws
}

source("../_shared/aggregate_metrics.R", local = TRUE)

draws <- release_draws()
run_cell <- function(i) {
  d <- draws[[i]]
  par <- params[i, ]
  counts <- tabulate(d$rep, nbins = n_iter)
  methods <- expand.grid(type = c("MP", "DP+", "Standard"),
                         setting = c("Conditional", "BY Adjusted"), stringsAsFactors = FALSE)
  evaluate <- function(j) {
    cond <- methods$setting[j] == "Conditional"
    level <- if (cond) alpha else alpha * (counts[d$rep] / par$p)
    ci <- interval_batch(d$y, level, methods$type[j], if (cond) par$ct)
    cbind(methods[j, ], summarise_draws(d, ci, counts), as.data.frame(par))
  }
  rows <- do.call(rbind, lapply(seq_len(nrow(methods)), evaluate))
  message("Completed cell ", i, " of ", nrow(params))
  rows
}

results <- compute_batches(seq_len(nrow(params)), run_cell)
stopifnot(nrow(results) == 6 * nrow(params), all(is.finite(results$mFCR)))
write.csv(results, "simulation_result.csv", row.names = FALSE)

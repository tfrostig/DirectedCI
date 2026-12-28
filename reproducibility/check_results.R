library(DirectedCI)
base <- "Simulations and Figures"
source(file.path(base, "_shared/interval_metrics.R"))
read_case <- function(subfolder, file) {
  read.csv(file.path(base, "Real Examples", subfolder, paste0(file, ".csv")))
}

source(file.path(base, "_shared/aggregate_metrics.R"))

check_aggregation <- function() {
  d <- data.frame(rep = c(3, 1, 3), mu = c(1, 0, -1))
  ci <- data.frame(lower = c(0, 0, -2), upper = c(2, 1, 0),
                   lower_closed = c(FALSE, FALSE, TRUE), upper_closed = TRUE)
  counts <- c(1, 0, 2, 0)
  y <- summarise_draws(d, ci, counts)
  expected_se <- sd(c(2/3, 0, -2/3, 0)) / (2 * 0.75)
  stopifnot(y$mFCR == 1/3, y$FCR == 1/4, y$SSD == .5, y$WSD == 1,
            abs(y$mFCR_se - expected_se) < 1e-10)
}

check_boundaries <- function() {
  ci <- interval_batch(c(2.9, -2.9), .05, "DP+", 1.96)
  mp <- interval_batch(2.9, .05, "MP", 1.96)
  stopifnot(ci$lower[1] == 0, mp$lower == 0, interval_scores(ci, 0)$miss[1],
            !interval_scores(mp, 0)$miss, !interval_scores(mp, 1)$strict,
            interval_scores(mp, 1)$weak, interval_scores(ci, 1)$strict[1])
  synthetic <- data.frame(lower = c(-1, 0, 1, -2), upper = c(0, 1, 2, 2),
                          lower_closed = c(TRUE, TRUE, FALSE, FALSE),
                          upper_closed = c(FALSE, TRUE, TRUE, TRUE))
  scores <- interval_scores(synthetic, c(0, 0, 1, 0))
  stopifnot(identical(scores$miss, c(TRUE, FALSE, TRUE, FALSE)),
            all(scores$minimum == c(0, 0, 1, 0)))
}

check_cases <- function() {
  vital <- read_case("Manson", "vital_intervals")
  ratio <- read_case("SURPASS", "ratio_intervals")
  diff <- read_case("SURPASS", "difference_intervals")
  gwas <- read_case("GWAS", "gwas_intervals")
  stopifnot(nrow(vital) == 30, nrow(gwas) == 84, nrow(ratio) == 12, nrow(diff) == 30)
  for (x in list(vital, ratio, diff, gwas)) {
    stopifnot(all(is.finite(x$xmin)), all(is.finite(x$xmax)), all(x$xmin <= x$xmax),
              all(interval_scores(x, 0)$miss == x$excludes_zero))
  }
  dp <- subset(vital, family == "DP-")
  by <- subset(dp, setting == "BY Adjusted CIs")
  cond <- subset(dp, setting == "Conditional CIs")
  stopifnot(sum(by$excludes_zero) == 4, sum(cond$excludes_zero) == 1,
            identical(by$label, cond$label), all(cond$upper - cond$lower < by$upper - by$lower),
            cond$label[cond$excludes_zero] == "Total MI")
  combined <- rbind(ratio, diff)
  adjusted <- subset(combined, setting == "BY Adjusted CIs")
  stopifnot(all(combined$selection == "printed"), all(combined$k == 7),
            all(combined$m == 12), all(diff$excludes_zero),
            setequal(ratio$label, c("All-Cause Death", "4-Point MACE")),
            length(unique(combined$label)) == 7L, all(table(combined$label) == 6L),
            !anyDuplicated(combined[c("label", "setting", "family")]),
            nrow(adjusted) == 21L, all(abs(adjusted$level - 0.05 * 7/12) < 1e-14),
            all(adjusted$excludes_zero))
  counts <- with(gwas, tapply(strict_positive, list(setting, family), sum))
  stopifnot(all(counts["BY Adjusted CIs", ] == 14),
            all(counts["Conditional CIs", c("Standard", "DP+", "MP")] == c(7, 9, 7)))
}

check_simulations <- function() {
  x <- read.csv(file.path(base, "FCR_Conditional_Comparision/simulation_result.csv"))
  y <- readRDS(file.path(base, "Method_Comparison_Over_Theta/method_summary_results.rds"))
  z <- readRDS(file.path(base, "BY_vs_Conditional_Envelope/by_vs_conditional_cis.rds"))
  stopifnot(nrow(x) == 1008, nrow(y$replicates) == 966000, nrow(z) == 7272,
            all(is.finite(z$lower)), all(is.finite(z$upper)),
            all(x$SSD <= x$WSD, na.rm = TRUE), all(is.na(x$WSD[x$snr == 0])),
            all(is.finite(x$mFCR_se)), all(is.finite(x$FCR_se)))
  reference <- subset(x, p == 20 & pi_1 == .05 & rho == .7 & snr == 0 & type == "DP+")
  expected <- ifelse(reference$setting == "Conditional", 46, 138)
  stopifnot(nrow(reference) == 2, all(abs(reference$mFCR * 1017 - expected) < 1e-6))
  d <- y$replicates
  stopifnot(all(is.na(d$SSD[d$Mus == 0])), all(is.na(d$WSD[d$Mus == 0])),
            all(interval_scores(d, d$Mus)$miss == d$missed))
  d <- subset(d, Mus != 0)
  scores <- interval_scores(d, d$Mus)
  stopifnot(all(scores$miss == d$missed), all(scores$strict == d$SSD),
            all(scores$weak == d$WSD), all(scores$minimum == d$minimal_effect))
}

check_aggregation()
check_boundaries()
check_cases()
check_simulations()
cat("Endpoint, application and full simulation checks passed.\n")

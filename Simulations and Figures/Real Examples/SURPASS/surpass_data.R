surpass_inputs <- function() {
  read_endpoints <- function(kind) {
    read.csv(paste0("../../../reproducibility/data/surpass_cvot_", kind, "_endpoints.csv"))
  }
  hr <- subset(read_endpoints("ratio"), name != "MACE-3 (Primary)")
  delta <- read_endpoints("difference")
  endpoints <- rbind(
    transform(hr, estimate = log(HR), lo = log(CI_lower), hi = log(CI_upper),
              pref_neg = TRUE, ratio = TRUE)[, c("name", "estimate", "lo", "hi", "pref_neg", "ratio")],
    transform(delta, lo = CI_lower, hi = CI_upper, ratio = FALSE)[,
      c("name", "estimate", "lo", "hi", "pref_neg", "ratio")])
  stopifnot(nrow(endpoints) == 12, !anyDuplicated(endpoints$name))
  transform(endpoints, se = (hi - lo) / (2 * qnorm(0.975)))
}

surpass_intervals <- function(ratios, printed) {
  dat <- surpass_inputs()
  ct <- qnorm(0.975)
  selected <- if (printed) dat$lo > 0 | dat$hi < 0 else abs(dat$estimate / dat$se) > ct
  sel <- dat[selected & dat$ratio == ratios, ]
  stopifnot(all(abs(sel$estimate / sel$se) > ct))
  ci <- compute_two_facet_long(sel$estimate, sel$se, sel$name, m = nrow(dat),
    direction = ifelse(sel$pref_neg, "negative", "positive"), ct = ct, k = sum(selected))
  scale <- if (ratios) exp else identity
  transform(ci, x = scale(mean_z * se), xmin = scale(lower * se), xmax = scale(upper * se),
            label = factor(label, levels = sel$name[order(sel$estimate)]),
            selection = if (printed) "printed" else "reconstructed")
}

surpass_results <- function(ratios) {
  main <- surpass_intervals(ratios, FALSE)
  sensitivity <- surpass_intervals(ratios, TRUE)
  outfile <- if (ratios) "ratio_intervals.csv" else "difference_intervals.csv"
  write.csv(rbind(main, sensitivity), outfile, row.names = FALSE)
  if (!ratios) main$family[main$family %in% c("DP+", "DP-")] <- "DP"
  main
}

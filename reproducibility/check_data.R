required <- c(
  vital = "reproducibility/data/vital_secondary_outcomes.csv",
  surpass_ratio = "reproducibility/data/surpass_cvot_ratio_endpoints.csv",
  surpass_difference = "reproducibility/data/surpass_cvot_difference_endpoints.csv"
)

if (!file.exists("DESCRIPTION")) {
  stop("Run this script from the DirectedCI repository root.")
}
if (!all(file.exists(required))) {
  stop("One or more reproducibility data files are missing.")
}

vital <- read.csv(required[["vital"]], stringsAsFactors = FALSE)
ratio <- read.csv(required[["surpass_ratio"]], stringsAsFactors = FALSE)
difference <- read.csv(required[["surpass_difference"]], stringsAsFactors = FALSE)

stopifnot(nrow(vital) == 22L, nrow(ratio) == 7L, nrow(difference) == 6L)
stopifnot(!anyNA(vital), !anyNA(ratio), !anyNA(difference))

vital_se <- (log(vital$upper) - log(vital$lower)) / (2 * qnorm(0.975))
ratio <- subset(ratio, name != "MACE-3 (Primary)")
stopifnot(nrow(ratio) == 6L, sum(ratio$CI_upper < 1 | ratio$CI_lower > 1) == 2L)
ratio_se <- (log(ratio$CI_upper) - log(ratio$CI_lower)) / (2 * qnorm(0.975))
difference_se <- (difference$CI_upper - difference$CI_lower) / (2 * qnorm(0.975))

stopifnot(sum(abs(log(vital$y) / vital_se) > qnorm(0.975)) == 5L)
stopifnot(sum(abs(log(ratio$HR) / ratio_se) > qnorm(0.975)) == 3L)
stopifnot(sum(abs(difference$estimate / difference_se) > qnorm(0.975)) == 5L)

cat("Validated 22 VITAL and 13 SURPASS-CVOT aggregate endpoint records.\n")

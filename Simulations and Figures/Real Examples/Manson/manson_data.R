## Manson et al. (2019) VITAL trial — 22 secondary endpoints.
## Sourced by both Manson figure scripts.

manson_data <- function() {
  dat <- read.csv(
    "../../../reproducibility/data/vital_secondary_outcomes.csv",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  ME_log <- (log(dat$upper) - log(dat$lower)) / 2
  dat$SE     <- ME_log / qnorm(0.975)
  dat$log_HR <- log(dat$y)
  dat$z_stat <- dat$log_HR / dat$SE
  dat
}

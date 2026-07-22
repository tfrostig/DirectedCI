## Manson et al. (2019) VITAL trial — 22 secondary endpoints.
## Sourced by both Manson figure scripts.

manson_data <- function() {
  dat <- data.frame(
    index = seq(1, 22, 1),
    name  = c("Major CVD", "Total MI", "Total Stroke", "CVD Death",
              "Invasive Cancer", "Breast Cancer", "Prostate Cancer", "Colorectal Cancer",
              "Cancer Death", "CVD Death (expanded)", "MI (fatal)", "Stroke (fatal)",
              "CABG/PCI", "Heart Failure", "Angina", "Transient Ischemic Attack",
              "Total Mortality", "Composite CVD", "MI + Stroke",
              "Hypertension (incident)", "Diabetes (incident)", "Fracture"),
    y     = c(0.93, 0.72, 1.04, 0.96, 0.78, 0.99, 0.83, 0.96, 1.32, 0.76,
              0.50, 1.10, 0.90, 1.15, 1.23, 0.97, 1.02, 0.89, 0.72, 1.13, 0.93, 0.97),
    lower = c(0.82, 0.59, 0.83, 0.76, 0.63, 0.73, 0.71, 0.74, 0.72, 0.49,
              0.26, 0.60, 0.70, 0.94, 0.83, 0.79, 0.90, 0.76, 0.55, 1.00, 0.73, 0.84),
    upper = c(1.04, 0.90, 1.31, 1.21, 0.95, 1.33, 0.97, 1.24, 2.39, 1.16,
              0.97, 2.01, 1.16, 1.39, 1.83, 1.20, 1.15, 1.05, 0.93, 1.28, 1.19, 1.12)
  )
  ME_log <- (log(dat$upper) - log(dat$lower)) / 2
  dat$SE     <- ME_log / qnorm(0.975)
  dat$log_HR <- log(dat$y)
  dat$z_stat <- dat$log_HR / dat$SE
  dat
}

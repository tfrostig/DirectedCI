## Comparison of dp+ AR vs quantile-based AR (using a fixed-epsilon solution).
## Outputs: ar_comparison_dp_vs_quantile.pdf, diff_comparison_dp_vs_quantile.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  library(DirectedCI)
  library(dplyr); library(tidyr); library(ggplot2)
})
source("../_shared/colors.R")
source("../_shared/theme.R")
source("../_shared/generate.R")

find_tilde_1   <- getFromNamespace("find_tilde_1",   "DirectedCI")
theta_1_finder <- getFromNamespace("theta_1_finder", "DirectedCI")

alpha <- 0.05
ct    <- 1.96
r_l   <- 1.3
r_u   <- 1

# Solve for epsilon such that the dp+ upper AR matches the quantile-based one
ar_r <- dp_conditional_ar(0, ct = ct, r = r_l, alpha = alpha)$ar
f <- function(eps) {
  ar_r_range <- range(ar_r, na.rm = TRUE)
  ar_r_range[2] - quantile_tn_outer(mu = 0, b = ct, 1 - alpha + eps)
}
eps_solution <- uniroot(f, interval = c(1e-10, 0.05), tol = 1e-12)$root

conditional_quantile_ar <- function(theta, ct, alpha, epsilon) {
  f <- function(nu) -ct - quantile_tn_outer(mu = nu, b = ct, 1 - alpha + epsilon)
  theta_1_minus <- uniroot(f, interval = c(-0.8, 0), tol = 1e-12)$root

  if (theta < theta_1_minus) {
    return(range(shortest_conditional_ar(theta, ct, alpha)$ar, na.rm = TRUE))
  }
  if (theta > theta_1_minus & theta <= 0) {
    upper <- quantile_tn_outer(mu = theta, b = ct, 1 - alpha + epsilon)
    lower <- quantile_tn_outer(mu = theta, b = ct, epsilon)
    return(c(lower, upper))
  }
  range(shortest_conditional_ar(theta, ct, alpha)$ar, na.rm = TRUE)
}

thetas <- seq(-3, 3, 0.01)

ar_dp <- generate_ar(thetas, "DP+",
  function(theta) range(dp_conditional_ar(theta, ct = ct, r = r_l, alpha = alpha)$ar,
                         na.rm = TRUE))
ar_q  <- generate_ar(thetas, "Quantile-based",
  function(theta) conditional_quantile_ar(theta, ct, alpha, eps_solution))

ars <- bind_rows(ar_dp, ar_q)

theta_tilde_1_up   <- tryCatch(find_tilde_1(ct, r_u, alpha),
                                error = function(e) theta_1_finder(ct, alpha))
theta_tilde_1_down <- -find_tilde_1(ct, r_l, alpha)

cmp_colors <- c(method_colors["DP+"], "Quantile-based" = "#d7191c")

p_cmp <- ggplot(ars, aes(x = thetas, color = type, linetype = type)) +
  geom_line(aes(y = lower), linewidth = 1) +
  geom_line(aes(y = upper), linewidth = 1) +
  geom_vline(xintercept = c(theta_tilde_1_down, theta_tilde_1_up),
             alpha = 0.5, color = "black", linetype = "dashed") +
  geom_hline(yintercept = c(-ct, ct), alpha = 0.3, linetype = "dotted") +
  scale_color_manual(name = "", values = cmp_colors) +
  guides(linetype = "none") +
  xlab(expression(theta)) +
  ylab("Acceptance Region (Y)") +
  theme_paper()

ggsave("ar_comparison_dp_vs_quantile.pdf", p_cmp, height = 6, width = 8)

ar_diff <- left_join(
  ar_dp %>% select(thetas, lower_dp    = lower, upper_dp    = upper),
  ar_q  %>% select(thetas, lower_quant = lower, upper_quant = upper),
  by = "thetas"
) %>% mutate(
  `Lower Bound Diff` = lower_dp - lower_quant,
  `Upper Bound Diff` = upper_dp - upper_quant
)

p_diff <- ar_diff %>%
  pivot_longer(cols = c(`Lower Bound Diff`, `Upper Bound Diff`),
               names_to = "Bound", values_to = "difference") %>%
  ggplot(aes(x = thetas, y = difference, color = Bound)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  coord_cartesian(xlim = c(-1, 0.5)) +
  xlab(expression(theta)) +
  ylab(expression("Difference (" * r * " fixed - " * epsilon * " fixed)")) +
  scale_color_manual(values = c("Lower Bound Diff" = "#E69F00",
                                 "Upper Bound Diff" = "#56B4E9")) +
  theme_paper()

ggsave("diff_comparison_dp_vs_quantile.pdf", p_diff, height = 6, width = 8)
cat("Wrote ar_comparison_dp_vs_quantile.pdf, diff_comparison_dp_vs_quantile.pdf\n")

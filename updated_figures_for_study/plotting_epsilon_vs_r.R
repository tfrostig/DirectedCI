devtools::load_all('..')
library(dplyr)
library(tidyr)
library(ggplot2)

theme_paper <- function(base_size = 16) {
  theme_minimal(base_size = base_size) +
    theme(
      axis.title      = element_text(size = 18),
      axis.text        = element_text(size = 16),
      strip.text       = element_text(size = 16),
      legend.text      = element_text(size = 16),
      legend.key.size  = unit(1.5, "cm"),
      legend.position  = "bottom",
      legend.direction = "horizontal",
      legend.title     = element_blank()
    )
}

# Helper from figures_paper.R
generate_ar <- function(mus, type = 'none', ar_func, ...) {
  ars <- NULL
  for (mu in mus) {
    ars <- rbind(ars, ar_func(mu, ...))
  }
  ar_res <- data.frame('thetas' = mus,
                       'lower'  = ars[,1],
                       'upper'  = ars[,2],
                       'type'   = rep(type, nrow(ars)))
  return(ar_res)
}

# Parameters
alpha <- 0.05
ct <- 1.96
r_l <- 1.3
r_u <- 1

# Solve for epsilon
ar_r <- dp_conditional_ar(0, ct=ct, r=r_l, alpha=alpha)$ar

f <- function(eps) {
  ar_r_range <- range(ar_r, na.rm = TRUE)
  ar_r_range[2] - quantile_tn_outer(mu = 0, b = ct, 1 - alpha + eps)
}

result <- uniroot(f, interval = c(1e-10, 0.05), tol = 1e-12)
eps_solution <- result$root
print(paste("Epsilon solution:", eps_solution))

f <- function(theta) {
  -ct - quantile_tn_outer(mu = theta, b = ct, 1 - alpha + eps_solution)
}

result <- uniroot(f, interval = c(-0.8, 0), tol = 1e-12)


# Define the conditional quantile AR function
conditional_quantile_ar <- function(theta, ct, alpha, epsilon) {
  f <- function(nu) {
    -ct - quantile_tn_outer(mu = nu, b = ct, 1 - alpha + epsilon)
  }

  result <- uniroot(f, interval = c(-0.8, 0), tol = 1e-12)
  theta_1_minus <- result$root


  if (theta < theta_1_minus) {
    return(range(shortest_conditional_ar(theta, ct, alpha)$ar, na.rm = TRUE))
  }
  if ((theta > theta_1_minus) & (theta <= 0)) {
    upper <- quantile_tn_outer(mu = theta, b = ct, 1 - alpha + epsilon)
    lower <- quantile_tn_outer(mu = theta, b = ct, epsilon)
    return(c(lower, upper))
  }
  if (theta > 0) {
    return(range(shortest_conditional_ar(theta, ct, alpha)$ar, na.rm = TRUE))
  }

}

# Generate ARs for comparison
theta_tilde_1_down <- -find_tilde_1(ct, r_l, alpha)

thetas <- seq(-3, 3, 0.01)

# AR for dp+ method
ar_dp_plus <- generate_ar(thetas, type = 'dp+',
                          function(theta) range(dp_conditional_ar(theta, ct=ct, r=r_l, alpha=alpha)$ar, na.rm=TRUE))

# AR for quantile-based method
ar_quantile <- generate_ar(thetas, type = 'Quantile-based',
                           function(mu) conditional_quantile_ar(mu, ct, alpha, eps_solution))

# Combine data
ars_comparison <- bind_rows(ar_dp_plus, ar_quantile)

# Find theta_tilde values for vertical lines
# When r_u = 1, tilde_1 = theta_1 (the shortest AR boundary)
theta_tilde_1_up <- tryCatch(
  find_tilde_1(ct, r_u, alpha),
  error = function(e) theta_1_finder(ct, alpha)
)
theta_tilde_1_down <- -find_tilde_1(ct, r_l, alpha)




# Create comparison plot
color_vec_extended <- c('dp+' = '#2b83ba', 'Quantile-based' = '#d7191c')

comparison_plot <- ggplot(ars_comparison,
                          aes(x = thetas, col = type, linetype = type)) +
  geom_line(aes(y = lower), linewidth = 1) +
  geom_line(aes(y = upper), linewidth = 1) +
  geom_vline(xintercept = c(theta_tilde_1_down, theta_tilde_1_up),
             alpha = 0.5, col = 'black', linetype = 'dashed') +
  geom_hline(yintercept = c(-ct, ct), alpha = 0.3, linetype = 'dotted') +
  xlab(expression(theta)) +
  ylab("Acceptance Region (Y)") +
  labs(col = "", linetype = "",
       title = paste0("Comparison of ARs (epsilon = ", round(eps_solution, 6), ")")) +
  scale_color_manual(name = '', values = color_vec_extended) +
  guides(linetype = 'none') +
  theme_paper()

print(comparison_plot)



ggsave('ar_comparison_dp_vs_quantile.pdf', height = 6, width = 8)

# Also create a difference plot to see how close they are
ar_dp_wide <- ar_dp_plus %>%
  select(thetas, lower, upper) %>%
  rename(lower_dp = lower, upper_dp = upper)

ar_quant_wide <- ar_quantile %>%
  select(thetas, lower, upper) %>%
  rename(lower_quant = lower, upper_quant = upper)

ar_diff <- left_join(ar_dp_wide, ar_quant_wide, by = "thetas") %>%
  mutate(`Lower Bound Diff` = (lower_dp - lower_quant),
         `Upper Bound Diff` = (upper_dp - upper_quant))

diff_plot <- ar_diff %>%
  pivot_longer(cols = c(`Lower Bound Diff`, `Upper Bound Diff`),
               names_to = "Bound", values_to = "difference") %>%
  ggplot(aes(x = thetas, y = difference, color = Bound)) +
  geom_line(linewidth = 1) +
  geom_hline(yintercept = 0, linetype = 'dashed') +
  xlab(expression(theta)) +
  xlim(c(-1, 0.5)) +
  ylab(expression("Difference (" * r * " fixed - " * epsilon * " fixed)")) +
  labs(title = "Difference between AR methods") +
  scale_color_manual(values = c("Lower Bound Diff" = "#E69F00", "Upper Bound Diff" = "#56B4E9")) +
  theme_paper()

print(diff_plot)
ggsave('diff_comparison_dp_vs_quantile.pdf', height = 6, width = 8)

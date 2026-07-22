## Equivariant vs non-equivariant CI comparison.
## Output: equivariant_vs_non_equivariant.pdf
##
## "Equivariant" here is the symmetric/asymmetric SHIFT of the standard CI by y
## (so the CI is a translation of a fixed interval). Defined inline below as
## `equivariant_pp_ci`.  The "DP+" CI is the package's direction-preferring
## marginal CI, which is NOT equivariant — it has special behavior near 0.

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../..")
  library(dplyr); library(ggplot2)
})
source("../_shared/colors.R")
source("../_shared/theme.R")
source("../_shared/generate.R")

# Equivariant asymmetric CI — kept verbatim from the PhD reference code
# (intentionally not the package's mp_marginal_ci, which is non-equivariant).
equivariant_pp_ci <- function(y, r, alpha) {
  ci_shortest <- 2 * qnorm(1 - alpha / 2)
  if (r > 1) {
    find_beta <- function(beta) (qnorm(1 - (alpha - beta)) - qnorm(beta)) - r * ci_shortest
    beta <- uniroot(find_beta, c(alpha / 2 - 1e-9, alpha))$root
  } else {
    beta <- alpha / 2
  }
  y + c(qnorm(beta), qnorm(1 - (alpha - beta)))
}

ys    <- seq(-6, 4, 0.01)
alpha <- 0.05

ci_dp  <- generate_ci(ys, "DP+",
                      function(y) dp_marginal_ci(y, r_l = 1.3, alpha = alpha))
ci_eq  <- generate_ci(ys, "Equivariant",
                      function(y) equivariant_pp_ci(y, r = 1.3, alpha = alpha))
ci_un  <- generate_ci(ys, "Standard",
                      function(y) equivariant_pp_ci(y, r = 1, alpha = alpha))

cis <- bind_rows(ci_dp, ci_eq, ci_un)

cmp_colors <- c(method_colors["DP+"], method_colors["Standard"], "Equivariant" = "#cccccc")

p <- ggplot(cis, aes(x = y, color = type, linetype = type)) +
  geom_line(aes(y = lower), linewidth = 1.1) +
  geom_line(aes(y = upper), linewidth = 1.1) +
  xlab("Y") + ylab(expression(theta)) +
  scale_color_manual(name = NULL, values = cmp_colors) +
  guides(linetype = "none") +
  theme_paper()

ggsave("equivariant_vs_non_equivariant.pdf", p, height = 5, width = 6)
cat("Wrote equivariant_vs_non_equivariant.pdf\n")

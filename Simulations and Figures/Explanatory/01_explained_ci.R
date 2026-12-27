## Explanatory figure: AR + CI construction with annotated cut segments.
## Output: explained_ci.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  library(DirectedCI)
  library(dplyr)
  library(ggplot2)
})
source("../_shared/colors.R")
source("../_shared/theme.R")
source("../_shared/generate.R")

alpha <- 0.4
r_l   <- 1.5
r_u   <- 1
ar_func <- function(theta) dp_marginal_ar(theta, r_l, r_u, switch_val = 0,
                                            alpha = alpha)

exp_theta <- c(-seq(1e-16, 2.25, 1e-3), 0, seq(1e-16, 1.2, 1e-3))

ar_dp <- generate_ar(exp_theta, type = "DP+",
                     function(mu) ar_func(mu)$ar[3:4]) %>%
  mutate(sign = case_when(
    thetas <  0 ~ "Negative",
    thetas == 0 ~ "Zero",
    thetas >  0 ~ "Positive"
  ))

# Segments at theta = 0 (transition where the AR loses 0)
seg_0 <- c(ar_func(0)$ar[3], ar_func(1e-16)$ar[3])
seg_1 <- c(ar_func(0)$ar[4], ar_func(1e-16)$ar[4])

z <- qnorm(1 - alpha / 2)
cut1 <- -0.35 - ar_func(0)$ar[4]
cut2 <- -z
limits <- function(y) dp_marginal_ci(y, r_l, alpha)
positive <- limits(0.35)
negative <- limits(-1.25)
crossing <- limits(-0.35)

dp_color <- method_colors[["DP+"]]

p <- ggplot(ar_dp, aes(x = thetas, group = sign)) +
  geom_line(aes(y = lower), linewidth = 1.1) +
  geom_line(aes(y = upper), linewidth = 1.1) +
  geom_point(data = filter(ar_dp, sign == "Zero"), aes(y = lower)) +
  geom_point(data = filter(ar_dp, sign == "Zero"), aes(y = upper)) +
  annotate("segment", x = 0, xend = 0, y = seg_0[1], yend = seg_0[2],
               linetype = "dashed") +
  annotate("segment", x = 0, xend = 0, y = seg_1[1], yend = seg_1[2],
               linetype = "dotted") +
  annotate("segment", x = 0, xend = positive[2], y = 0.35, yend = 0.35,
               linetype = "dotted", color = dp_color) +
  annotate("segment", x = negative[1], xend = 0, y = -1.25, yend = -1.25,
               linetype = "dashed", color = dp_color) +
  annotate("segment", x = crossing[1], xend = crossing[2], y = -0.35, yend = -0.35,
               linetype = "solid") +
  annotate("segment", x = crossing[1], xend = cut2, y = -0.35, yend = -0.35,
               linetype = "solid", color = dp_color, linewidth = 1.25) +
  annotate("segment", x = cut2, xend = cut1, y = -0.35, yend = -0.35,
               linetype = "solid", color = dp_color, linewidth = 0.5) +
  annotate("segment", x = cut1, xend = crossing[2], y = -0.35, yend = -0.35,
               linetype = "solid", color = dp_color, linewidth = 1.25) +
  xlab(expression(theta)) + ylab("Y") +
  theme_paper() +
  theme(legend.position = "none")

ggsave("explained_ci.pdf", p, height = 4, width = 6)
cat("Wrote explained_ci.pdf\n")

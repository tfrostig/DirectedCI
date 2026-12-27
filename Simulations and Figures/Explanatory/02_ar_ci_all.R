## Joint AR + CI panel for marginal and conditional settings.
## Output: ar_ci_all.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  library(DirectedCI)
  library(dplyr); library(ggplot2); library(cowplot)
})
source("../_shared/colors.R")
source("../_shared/theme.R")
source("../_shared/generate.R")

alpha  <- 0.05
ct     <- qnorm(1 - alpha / 2)
thetas <- seq(-15, 15, 0.001)
ys     <- seq(-9, 9, 0.01)

# ── Marginal ARs and CIs ─────────────────────────────────────────────────────
ar_mp_m  <- generate_ar(thetas, "MP",
                        function(mu) mp_marginal_ar(mu, r = 1.3)$ar[3:4])
ar_dp_m  <- generate_ar(thetas, "DP+",
                        function(mu) dp_marginal_ar(mu, r_l = 1.3, r_u = 1)$ar[3:4])
ar_un_m  <- generate_ar(thetas, "Standard",
                        function(mu) shortest_marginal_ar(mu)$ar[3:4])
ars_marg <- bind_rows(ar_un_m, ar_mp_m, ar_dp_m)

ci_mp_m  <- generate_ci(ys, "MP",
                        function(y) mp_marginal_ci(y, r = 1.3, alpha = alpha))
ci_dp_m  <- generate_ci(ys, "DP+",
                        function(y) dp_marginal_ci(y, r_l = 1.3, alpha = alpha))
ci_un_m  <- generate_ci(ys, "Standard",
                        function(y) c(y + qnorm(alpha / 2), y - qnorm(alpha / 2)))
cis_marg <- bind_rows(ci_un_m, ci_mp_m, ci_dp_m)

# ── Conditional ARs and CIs ──────────────────────────────────────────────────
thetas_c <- seq(-3, 3, 0.01)
ar_un_c  <- generate_ar(thetas_c, "Standard",
                        function(theta) range(shortest_conditional_ar(theta, ct = ct, alpha = alpha)$ar, na.rm = TRUE))
ar_mp_c  <- generate_ar(thetas_c, "MP",
                        function(theta) range(mp_conditional_ar(theta, ct = ct, r = 1.3, alpha = alpha)$ar, na.rm = TRUE))
ar_dp_c  <- generate_ar(thetas_c, "DP+",
                        function(theta) range(dp_conditional_ar(theta, ct = ct, r = 1.3, alpha = alpha)$ar, na.rm = TRUE))
ars_cond <- bind_rows(ar_un_c, ar_mp_c, ar_dp_c)

ys_c     <- c(seq(-5, -ct - 0.01, 0.01), seq(ct + 0.01, 5, 0.01))
ci_un_c  <- generate_ci(ys_c, "Standard",
                        function(y) shortest_conditional_ci(y, ct = ct, alpha = alpha))
ci_mp_c  <- generate_ci(ys_c, "MP",
                        function(y) mp_conditional_ci(y, ct = ct, r = 1.3, alpha = alpha))
ci_dp_c  <- generate_ci(ys_c, "DP+",
                        function(y) dp_conditional_ci(y, ct = ct, r = 1.3, alpha = alpha))
cis_cond <- bind_rows(ci_un_c, ci_mp_c, ci_dp_c)

# ── Combine ──────────────────────────────────────────────────────────────────
all_ars <- bind_rows(
  ars_marg %>% mutate(setting = "Marginal"),
  ars_cond %>% mutate(setting = "Conditional")
) %>% mutate(setting = factor(setting, levels = c("Marginal", "Conditional"), ordered = TRUE))

all_cis <- bind_rows(
  cis_marg %>% mutate(setting = "Marginal"),
  cis_cond %>% mutate(setting = "Conditional")
) %>% mutate(setting = factor(setting, levels = c("Marginal", "Conditional"), ordered = TRUE))

# Linetypes follow the reference plot's ggplot default mapping (Standard solid,
# MP dashed, DP+ dotted by factor order).
type_levels    <- c("Standard", "MP", "DP+")
all_ars$type   <- factor(all_ars$type, levels = type_levels)
all_cis$type   <- factor(all_cis$type, levels = type_levels)

big_theme <- theme(
  axis.title       = element_text(size = 18),
  axis.text        = element_text(size = 15),
  legend.text      = element_text(size = 16),
  legend.title     = element_text(size = 16),
  legend.key.width = unit(2, "lines"),
  strip.text       = element_text(face = "bold", size = 15),
  panel.border     = element_rect(color = "grey", fill = NA, linewidth = 1)
)

# ── AR panel ─────────────────────────────────────────────────────────────────
ar_plot <- ggplot(all_ars, aes(x = thetas, col = type, linetype = type)) +
  geom_line(data = filter(all_ars, lower <= -ct, setting == "Conditional"),
            aes(y = lower), linewidth = 1) +
  geom_line(data = filter(all_ars, upper <= -ct, setting == "Conditional"),
            aes(y = upper), linewidth = 1) +
  geom_line(data = filter(all_ars, upper >= ct, setting == "Conditional"),
            aes(y = upper), linewidth = 1) +
  geom_line(data = filter(all_ars, lower >= ct, setting == "Conditional"),
            aes(y = lower), linewidth = 1) +
  geom_line(data = filter(all_ars, setting == "Marginal"), aes(y = lower), linewidth = 1) +
  geom_line(data = filter(all_ars, setting == "Marginal"), aes(y = upper), linewidth = 1) +
  scale_color_manual(name    = "", values = method_colors) +
  scale_linetype_manual(name = "", values = c("Standard" = "solid",
                                                "MP" = "dashed",
                                                "DP+" = "dotted")) +
  facet_grid(setting ~ ., switch = "y") +
  coord_cartesian(xlim = c(-3, 3), ylim = c(-7, 7)) +
  ylab("Y") + xlab(expression(theta)) +
  theme_paper() + big_theme +
  theme(strip.placement = "outside")

# ── CI panel ─────────────────────────────────────────────────────────────────
ci_plot <- ggplot(all_cis, aes(x = y, col = type, linetype = type)) +
  geom_line(data = filter(all_cis, y < -ct), aes(y = lower), linewidth = 0.85) +
  geom_line(data = filter(all_cis, y > ct),  aes(y = lower), linewidth = 0.85) +
  geom_line(data = filter(all_cis, y < -ct), aes(y = upper), linewidth = 0.85) +
  geom_line(data = filter(all_cis, y > ct),  aes(y = upper), linewidth = 0.85) +
  geom_line(data = filter(all_cis, y < ct & y > -ct), aes(y = upper), linewidth = 0.85) +
  geom_line(data = filter(all_cis, y < ct & y > -ct), aes(y = lower), linewidth = 0.85) +
  scale_color_manual(name    = "", values = method_colors) +
  scale_linetype_manual(name = "", values = c("Standard" = "solid",
                                                "MP" = "dashed",
                                                "DP+" = "dotted")) +
  facet_grid(setting ~ ., switch = "y") +
  coord_cartesian(xlim = c(-5, 5), ylim = c(-10, 10)) +
  xlab("Y") + ylab(expression(theta)) +
  theme_paper() + big_theme +
  theme(strip.placement  = "outside",
        strip.text.y     = element_blank(),
        strip.background.y = element_blank())

fig <- combine_plots(ar_plot, ci_plot,
                      labels = c("A    Acceptance region", "B    Confidence interval"))

ggsave("ar_ci_all.pdf", fig, height = 8, width = 12)
cat("Wrote ar_ci_all.pdf\n")

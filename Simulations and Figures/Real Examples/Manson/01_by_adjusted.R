## Manson §5.1 — BY-Adjusted CIs across all 22 endpoints.
## Layout matches papers/Manson_Analysis.Rmd §5.1 (Figure 3) exactly.
##
## Output: manson_by_adjusted.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  library(DirectedCI)
  library(dplyr); library(tidyr); library(ggplot2)
})
source("../../_shared/colors.R")
source("../../_shared/theme.R")
source("manson_data.R")

dat   <- manson_data()
m     <- nrow(dat)
alpha <- 0.05
ct    <- qnorm(1 - alpha / 2)
r     <- 1.3
R     <- sum(abs(dat$z_stat) > ct)
by_alpha <- (R / m) * alpha
by_z     <- qnorm(1 - by_alpha / 2)
bonf_z   <- qnorm(1 - alpha / (2 * m))

# ── Compute all four CIs per endpoint (HR scale) ─────────────────────────────
results <- dat %>%
  mutate(
    std_lower  = y * exp(-qnorm(0.975) * SE),
    std_upper  = y * exp( qnorm(0.975) * SE),
    bonf_lower = y * exp(-bonf_z      * SE),
    bonf_upper = y * exp( bonf_z      * SE)
  )
results$by_std_lower <- NA_real_; results$by_std_upper <- NA_real_
results$by_dp_lower  <- NA_real_; results$by_dp_upper  <- NA_real_

results$open_upper <- FALSE
for (i in seq_len(nrow(results))) {
  z   <- results$z_stat[i]
  se  <- results$SE[i]
  hr  <- results$y[i]
  if (abs(z) > ct) {
    results$by_std_lower[i] <- hr * exp(-by_z * se)
    results$by_std_upper[i] <- hr * exp( by_z * se)
    by_dp_z <- dn_marginal_ci(z, r_l = r, alpha = by_alpha, details = TRUE)
    results$open_upper[i] <- !by_dp_z$upper_closed
    results$by_dp_lower[i] <- exp(by_dp_z$lower * se)
    results$by_dp_upper[i] <- exp(by_dp_z$upper * se)
  }
}

# ── Pivot to long format with one row per (endpoint, method, bound) ──────────
plot_data <- results %>%
  select(index, open_upper, name, y, significant = z_stat,
         std_lower, std_upper, bonf_lower, bonf_upper,
         by_std_lower, by_std_upper, by_dp_lower, by_dp_upper) %>%
  arrange(y) %>%
  mutate(rank = row_number())

ci_long <- plot_data %>%
  pivot_longer(
    cols = c(std_lower, std_upper, bonf_lower, bonf_upper,
             by_std_lower, by_std_upper, by_dp_lower, by_dp_upper),
    names_to = c("method", "bound"),
    names_pattern = "(.*)_(lower|upper)",
    values_to = "value"
  ) %>%
  pivot_wider(names_from = bound, values_from = value) %>%
  filter(!is.na(lower) & !is.na(upper)) %>%
  mutate(method_label = factor(case_when(
    method == "std"    ~ "Uncorrected Standard",
    method == "bonf"   ~ "Bonferroni Standard",
    method == "by_std" ~ "BY Standard",
    method == "by_dp"  ~ "BY DP-"
  ), levels = c("Uncorrected Standard", "Bonferroni Standard", "BY Standard", "BY DP-")))

method_palette <- c(
  "Uncorrected Standard" = "#d7191c",
  "Bonferroni Standard"  = "gray50",
  "BY Standard"          = "#2b83ba",
  "BY DP-"               = "#168477"
)
method_lt <- c(
  "Uncorrected Standard" = "solid",
  "Bonferroni Standard"  = "dotdash",
  "BY Standard"          = "solid",
  "BY DP-"               = "solid"
)

# Manual x offsets so each method's vertical CI gets its own column
ci_long <- ci_long %>%
  mutate(x_offset = case_when(
    method_label == "Uncorrected Standard" ~ -0.25,
    method_label == "Bonferroni Standard"  ~ -0.08,
    method_label == "BY Standard"          ~  0.08,
    method_label == "BY DP-"               ~  0.25
  ),
  rank_adj = rank + x_offset)

endpoint_names <- plot_data %>% select(rank, name) %>% distinct()

p <- ggplot(ci_long, aes(x = rank_adj, color = method_label, linetype = method_label)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "gray50", linewidth = 0.5) +
  geom_segment(aes(xend = rank_adj, y = lower, yend = upper), linewidth = 0.9) +
  geom_point(data = filter(ci_long, method_label == "Uncorrected Standard"),
             aes(y = y), color = "#d7191c", shape = 15, size = 3) +
  geom_point(data = filter(ci_long, method_label == "BY DP-", open_upper),
             aes(y = upper), shape = 21, fill = "white", size = 2, show.legend = FALSE) +
  scale_color_manual(values = method_palette, name = "CI Method") +
  scale_linetype_manual(values = method_lt, name = "CI Method") +
  scale_x_continuous(breaks = endpoint_names$rank, labels = endpoint_names$name) +
  scale_y_continuous(breaks = seq(0, 2.5, 0.25)) +
  labs(x = "Endpoint (ordered by HR)", y = "Hazard Ratio") +
  theme_paper() +
  theme(
    plot.title       = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 11)
  )

ggsave("manson_by_adjusted.pdf", p, height = 8, width = 12)
cat("Wrote manson_by_adjusted.pdf\n")

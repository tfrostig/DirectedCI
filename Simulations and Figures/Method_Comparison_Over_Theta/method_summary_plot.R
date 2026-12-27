## Render simulation_summary_result.pdf from cached method_summary RDS.
## Iteration-friendly.

suppressMessages({
  library(dplyr); library(ggplot2); library(ggh4x)
})
source("../_shared/colors.R")
source("../_shared/theme.R")

if (!file.exists("method_summary_results.rds")) {
  stop("method_summary_results.rds not found. Run method_summary_data.R first.")
}
res <- readRDS("method_summary_results.rds")
summary_df <- res$summary

summary_df <- summary_df %>%
  mutate(is_sign = grepl("Sign", metric_label),
         side = ifelse(is_sign, sign(Mus), 0)) %>%
  filter(!is_sign | Mus != 0) %>%
  mutate(
    type = case_when(
      type == "dp+" ~ "DP+",
      type == "dp-" ~ "DP-",
      TRUE          ~ type
    ),
    setting = factor(setting, levels = c("Marginal", "Conditional"), ordered = TRUE),
    metric_label = factor(
      metric_label,
      levels = c("Probability of Sign Determination", "Strict Sign Determination", "Length", "Minimal Effect Estimate"),
      labels = c("Weak correct sign", "Strict correct sign", "Length", "Signed minimum"),
      ordered = TRUE
    ),
    type = factor(type, levels = c("Standard", "DP+", "MP"))
  )

palette <- c("Standard" = "#d7191c", "DP+" = "#2b83ba", "MP" = "#18835a")

linetypes <- c("Standard" = "22", "DP+" = "44", "MP" = "84")

p <- ggplot(summary_df,
            aes(x = Mus, y = mean_v, color = type, fill = type,
                linetype = type, group = interaction(type, side))) +
  geom_ribbon(aes(ymin = mean_v - 1.96 * se_v, ymax = mean_v + 1.96 * se_v),
              alpha = 0.18, color = NA) +
  geom_line(linewidth = 1) +
  facet_grid2(setting ~ metric_label, scales = "free_y",
              independent = "y", switch = "y") +
  coord_cartesian(xlim = c(-4, 4)) +
  scale_color_manual(name = "", values = palette) +
  scale_fill_manual(name = "",  values = palette, guide = "none") +
  scale_linetype_manual(name = "", values = linetypes) +
  xlab(expression(theta)) + ylab("") +
  theme_paper() +
  theme(strip.placement = "outside")

ggsave("simulation_summary_result.pdf", label_panels(p), height = 8, width = 16)
cat("Wrote simulation_summary_result.pdf\n")

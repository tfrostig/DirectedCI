## Explanatory subfigure: Length + Minimal Effect Size from the FCR/Conditional
## simulation. A 2-panel slice of fcr_cond_compare_combined.pdf for the paper's
## explanatory section.
##
## Source data: ../FCR_Conditional_Comparision/simulation_result.csv
## Output:      fcr_cond_compare_len_min_effect.pdf

suppressMessages({
  library(dplyr); library(tidyr); library(ggplot2)
})
source("../_shared/colors.R")
source("../_shared/theme.R")

sim_csv <- "../FCR_Conditional_Comparision/simulation_result.csv"
if (!file.exists(sim_csv)) {
  stop("simulation_result.csv not found. Run FCR_Conditional_Comparision/fcr_simulation.R first.")
}
raw <- read.csv(sim_csv)

metric_cols <- c("Length", "min_effect")
se_cols     <- c("Length_se", "min_effect_se")

values <- raw %>%
  pivot_longer(all_of(metric_cols), names_to = "metric", values_to = "value")
ses <- raw %>%
  pivot_longer(all_of(se_cols), names_to = "metric_se", values_to = "value_se") %>%
  mutate(metric = sub("_se$", "", metric_se)) %>%
  select(-metric_se)
id_cols <- setdiff(names(raw), c(metric_cols, se_cols,
                                 "mFCR", "FCR", "WSD", "SSD",
                                 "mFCR_se", "FCR_se", "WSD_se", "SSD_se"))
long <- values %>% left_join(ses, by = c(id_cols, "metric")) %>%
  mutate(type = case_when(
    type == "Unadjusted" ~ "Standard",
    type == "dp+"        ~ "DP+",
    type == "dp-"        ~ "DP-",
    TRUE                 ~ type
  ))

type_lvls <- c("Standard", "DP+", "MP")
sett_lvls <- c("BY Adjusted", "Conditional")
pi_keep   <- c(0.05, 0.5)
label_pi  <- c("0.05" = "Sparse: 5% non-null",
               "0.5"  = "Dense: 50% non-null")

d <- long %>%
  filter(metric %in% metric_cols, rho == 0.7, p == 20,
         pi_1 %in% pi_keep, ct < 2) %>%
  mutate(
    type    = factor(type,    levels = type_lvls),
    setting = factor(setting, levels = sett_lvls),
    pi_1    = factor(pi_1,    levels = pi_keep,
                     labels  = label_pi[as.character(pi_keep)]),
    metric_label = factor(case_when(
      metric == "Length"     ~ "Length",
      metric == "min_effect" ~ "Minimal Effect Size"
    ), levels = c("Length", "Minimal Effect Size"))
  )

fcr_colors <- c("Standard" = "#d7191c", "DP+" = "#2b83ba", "MP" = "#abdda4")
fcr_lt     <- c("Conditional" = "solid", "BY Adjusted" = "twodash")

p <- ggplot(d, aes(x = snr, y = value, color = type,
                   fill = type, linetype = setting)) +
  geom_ribbon(aes(ymin = value - 1.96 * value_se,
                  ymax = value + 1.96 * value_se),
              alpha = 0.15, color = NA, show.legend = FALSE) +
  geom_line(linewidth = 0.9) +
  geom_point(aes(shape = type), size = 2) +
  facet_grid(metric_label ~ pi_1, scales = "free_y", switch = "y") +
  scale_color_manual(name = "Method",  values = fcr_colors) +
  scale_fill_manual( name = "Method",  values = fcr_colors, guide = "none") +
  scale_linetype_manual(name = "Setting", values = fcr_lt) +
  scale_shape_manual(name = "Method",
                     values = c("Standard" = 16, "DP+" = 17, "MP" = 15)) +
  labs(x = expression(theta), y = NULL) +
  theme_paper() +
  theme(strip.placement = "outside") +
  guides(color    = guide_legend(order = 1, override.aes = list(linetype = "solid")),
         shape    = guide_legend(order = 1),
         linetype = guide_legend(order = 2))

ggsave("fcr_cond_compare_len_min_effect.pdf", p, height = 7, width = 11)
cat("Wrote fcr_cond_compare_len_min_effect.pdf\n")

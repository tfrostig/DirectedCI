## Plot the FCR / power / length results from simulation_result.csv.
## Renders 4 PDFs:
##   fcr_cond_compare_error.pdf      — FCR + mFCR by SNR
##   fcr_cond_compare_power.pdf      — Weak correct sign (WSD + SSD)
##   fcr_cond_compare_combined.pdf   — Length + mFCR + Sign Det. + Min Effect (paper figure)
##   fcr_cond_compare_combined_appendix_m20.pdf
##   fcr_cond_compare_combined_appendix_m50.pdf

suppressMessages({
  library(DirectedCI)
  library(dplyr); library(tidyr); library(ggplot2); library(ggh4x)
})
source("../_shared/colors.R")
source("../_shared/theme.R")

raw <- read.csv("simulation_result.csv")

# Reshape into long with one row per (cell, metric) pair
se_cols <- c("mFCR_se", "FCR_se", "Length_se", "WSD_se", "SSD_se", "min_effect_se")
metric_cols <- c("mFCR", "FCR", "Length", "WSD", "SSD", "min_effect")

values  <- raw %>%
  pivot_longer(cols = all_of(metric_cols),
               names_to = "metric", values_to = "value")
ses     <- raw %>%
  pivot_longer(cols = all_of(se_cols),
               names_to = "metric_se", values_to = "value_se") %>%
  mutate(metric = sub("_se$", "", metric_se)) %>%
  select(-metric_se)
id_cols <- setdiff(names(raw), c(metric_cols, se_cols))
long    <- values %>% left_join(ses, by = c(id_cols, "metric")) %>%
  # Canonical labels: Standard / DP+ / MP
  mutate(type = case_when(
    type == "Unadjusted" ~ "Standard",
    type == "dp+"        ~ "DP+",
    type == "dp-"        ~ "DP-",
    TRUE                 ~ type
  ))

# ── Palette / linetype ──────────────────────────────────────────────────────
fcr_colors <- c("Standard" = "#d7191c", "DP+" = "#2b83ba", "MP" = "#18835a")
fcr_lt     <- c("Conditional" = "solid", "BY Adjusted" = "twodash")
type_lvls  <- c("Standard", "DP+", "MP")
sett_lvls  <- c("BY Adjusted", "Conditional")

label_pi <- c("0.05" = "Sparse: 5% assigned",
              "0.1"  = "10% assigned",
              "0.2"  = "20% assigned",
              "0.5"  = "Dense: 50% assigned")

prep <- function(df, metrics, rho_val = 0.7, pi_keep = c(0.05, 0.5),
                 p_val = 20, ct_lt = 2) {
  out <- df %>%
    filter(metric %in% metrics, rho == rho_val,
           pi_1 %in% pi_keep, p == p_val, ct < ct_lt) %>%
    mutate(
      type    = factor(type,    levels = type_lvls),
      setting = factor(setting, levels = sett_lvls),
      pi_1    = factor(pi_1,    levels = pi_keep,
                       labels  = label_pi[as.character(pi_keep)]),
      metric_label = case_when(
        metric == "mFCR"       ~ "mFCR",
        metric == "FCR"        ~ "FCR",
        metric == "Length"     ~ "Length",
        metric == "WSD"        ~ "Weak correct sign",
        metric == "SSD"        ~ "Strict correct sign",
        metric == "min_effect" ~ "Signed minimum"
      )
    )
  out
}

base_layers <- function(d, metric_order) {
  d <- d %>% mutate(metric_label = factor(metric_label, levels = metric_order))
  d <- d %>% filter(is.finite(value)) %>%
    mutate(side = ifelse(metric %in% c("WSD", "SSD"), sign(snr), 0))
  ggplot(d, aes(x = snr, y = value, color = type,
                fill = type, linetype = setting, group = interaction(type, setting, side))) +
    geom_ribbon(aes(ymin = value - 1.96 * value_se,
                    ymax = value + 1.96 * value_se), alpha = 0.15,
                color = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.9) +
    geom_point(aes(shape = type), size = 2) +
    scale_color_manual(name = "Method",  values = fcr_colors) +
    scale_fill_manual( name = "Method",  values = fcr_colors, guide = "none") +
    scale_linetype_manual(name = "Setting", values = fcr_lt) +
    scale_shape_manual(name = "Method", values = c("Standard" = 16, "DP+" = 17, "MP" = 15)) +
    labs(x = expression(theta), y = NULL) +
    theme_paper() +
    theme(strip.placement = "outside") +
    guides(color    = guide_legend(order = 1, override.aes = list(linetype = "solid")),
           shape    = guide_legend(order = 1),
           linetype = guide_legend(order = 2))
}

# ── Figure: Error (FCR + mFCR) ──────────────────────────────────────────────
d_err <- prep(long, c("FCR", "mFCR"), rho_val = -0.7, pi_keep = c(0.05, 0.5))
p_err <- base_layers(d_err, c("FCR", "mFCR")) +
  facet_grid(metric_label ~ pi_1, scales = "free_y", switch = "y") +
  geom_hline(yintercept = 0.05, color = "grey50", linetype = "dotted")
ggsave("fcr_cond_compare_error.pdf", p_err, height = 7, width = 11)

# ── Figure: Power (WSD + SSD) ───────────────────────────────────────────────
d_pow <- prep(long, c("WSD", "SSD"), rho_val = -0.7, pi_keep = c(0.05, 0.5))
p_pow <- base_layers(d_pow,
                      c("Weak correct sign",
                        "Strict correct sign")) +
  facet_grid(metric_label ~ pi_1, scales = "free_y", switch = "y")
ggsave("fcr_cond_compare_power.pdf", p_pow, height = 7, width = 11)

# ── Figure: Combined (paper figure 10) ──────────────────────────────────────
d_all <- prep(long, c("Length", "mFCR", "WSD", "min_effect"),
              rho_val = 0.7, pi_keep = c(0.05, 0.5))
p_all <- base_layers(d_all,
                      c("Length", "mFCR",
                        "Weak correct sign",
                        "Signed minimum")) +
  facet_nested(metric_label ~ pi_1 + setting,
               scales = "free_y", switch = "y",
               nest_line = element_line(linewidth = 0.4)) +
  guides(linetype = "none")
ggsave("fcr_cond_compare_combined.pdf", label_panels(p_all), height = 11, width = 16)

# ── Appendix tables: full results, p = 20 / p = 50 ──────────────────────────
appendix <- function(p_val) {
  d <- long %>%
    filter(metric %in% c("FCR", "mFCR", "Length", "WSD", "min_effect"),
           rho == 0.7, p == p_val) %>%
    mutate(
      type    = factor(type,    levels = type_lvls),
      setting = factor(setting, levels = sett_lvls),
      pi_1    = factor(
        paste0(100 * pi_1, "% assigned"),
        levels = paste0(c(5, 10, 20, 50), "% assigned")
      ),
      metric_label = factor(case_when(
        metric == "mFCR"       ~ "mFCR",
        metric == "FCR"        ~ "FCR",
        metric == "Length"     ~ "Length",
        metric == "WSD"        ~ "Weak correct sign",
        metric == "min_effect" ~ "Signed minimum"
      ), levels = c("FCR", "mFCR", "Length",
                    "Weak correct sign", "Signed minimum")))
  d <- d %>% filter(is.finite(value)) %>%
    mutate(side = ifelse(metric %in% c("WSD", "SSD"), sign(snr), 0))
  ggplot(d, aes(x = snr, y = value, color = type,
                fill = type, linetype = setting, group = interaction(type, setting, side))) +
    geom_hline(data = distinct(filter(d, metric %in% c("FCR", "mFCR")), metric_label),
               aes(yintercept = 0.05), color = "grey45", linetype = "dotted") +
    geom_ribbon(aes(ymin = value - 1.96 * value_se,
                    ymax = value + 1.96 * value_se), alpha = 0.15,
                color = NA, show.legend = FALSE) +
    geom_line(linewidth = 0.8) +
    geom_point(aes(shape = type), size = 1.6) +
    facet_grid(metric_label ~ pi_1, scales = "free_y", switch = "y") +
    scale_color_manual(name = "Method",  values = fcr_colors) +
    scale_fill_manual( name = "Method",  values = fcr_colors, guide = "none") +
    scale_linetype_manual(name = "Setting", values = fcr_lt) +
    scale_shape_manual(name = "Method", values = c("Standard" = 16, "DP+" = 17, "MP" = 15)) +
    labs(x = expression(theta), y = NULL) +
    theme_paper() +
    theme(strip.placement = "outside") +
    guides(color    = guide_legend(order = 1, override.aes = list(linetype = "solid")),
           shape    = guide_legend(order = 1),
           linetype = guide_legend(order = 2))
}

ggsave("fcr_cond_compare_combined_appendix_m20.pdf",
       label_panels(appendix(20)), height = 11, width = 14)
ggsave("fcr_cond_compare_combined_appendix_m50.pdf",
       label_panels(appendix(50)), height = 11, width = 14)

cat("Wrote fcr_cond_compare_*.pdf  (5 plots)\n")

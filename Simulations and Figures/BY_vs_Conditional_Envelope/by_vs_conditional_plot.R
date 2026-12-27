## Render comparing_fcr_and_conditional.pdf from cached CI data.
## Two facets (setting): "Standard" (BY-shortest family) | "DP+" (BY-DP+ family).
## Greys: 25% / 5% / 1% of selection — light to dark for stricter selection.
## Conditional CIs overlaid as a thick dashed red line, with a dash phase that
## differs from any BY pattern so the lines remain distinguishable when close.

suppressMessages({
  library(dplyr); library(ggplot2); library(ggh4x)
})
source("../_shared/colors.R")
source("../_shared/theme.R")

if (!file.exists("by_vs_conditional_cis.rds")) {
  stop("by_vs_conditional_cis.rds not found. Run by_vs_conditional_data.R first.")
}

all_cis <- readRDS("by_vs_conditional_cis.rds") %>%
  mutate(setting = case_when(
    setting == "Unadjusted"      ~ "Standard",
    setting == "Sign Preference" ~ "DP+",
    TRUE                          ~ setting
  ))

keep_props <- c("25%", "5%", "1%")
by_grey <- c("25%" = "grey65", "5%" = "grey30", "1%" = "grey5")

by_df   <- all_cis %>% filter(Proportion %in% keep_props)
cond_df <- all_cis %>% filter(Proportion == "Conditional")

series_levels    <- c(keep_props, "Conditional")
series_colors    <- c(by_grey, "Conditional" = "#d7191c")
# Each series gets a distinct dash pattern. Conditional uses a custom "8242"
# (long dash + medium gap + short dash + small gap) that does not match any of
# the BY patterns, so coincident lines remain readable.
series_linetypes <- c("25%" = "longdash", "5%" = "dashed", "1%" = "dotted",
                       "Conditional" = "8242")
series_labels    <- c("25%" = "BY 25%", "5%" = "BY 5%", "1%" = "BY 1%",
                       "Conditional" = "Conditional")

# Pin x-axis ranges per facet column: Y < 0 in [-5, -2], Y > 0 in [2, 4].
x_scales <- list(
  scale_x_continuous(limits = c(-5, -2)),
  scale_x_continuous(limits = c( 2,  4))
)

p <- ggplot(mapping = aes(x = y)) +
  geom_line(data = by_df, aes(y = lower, color = Proportion, linetype = Proportion,
                              group = interaction(setting, Proportion)),
            linewidth = 0.8) +
  geom_line(data = by_df, aes(y = upper, color = Proportion, linetype = Proportion,
                              group = interaction(setting, Proportion)),
            linewidth = 0.8) +
  geom_line(data = cond_df,
            aes(y = lower, group = interaction(setting, Proportion),
                color = "Conditional", linetype = "Conditional"),
            linewidth = 1.3) +
  geom_line(data = cond_df,
            aes(y = upper, group = interaction(setting, Proportion),
                color = "Conditional", linetype = "Conditional"),
            linewidth = 1.3) +
  facet_grid(setting ~ Comparison, scales = "free_x", switch = "y") +
  facetted_pos_scales(x = x_scales) +
  scale_color_manual(name = NULL, breaks = series_levels,
                     labels = series_labels, values = series_colors) +
  scale_linetype_manual(name = NULL, breaks = series_levels,
                        labels = series_labels, values = series_linetypes) +
  coord_cartesian(ylim = c(-8, 8)) +
  labs(x = "Y", y = expression(theta)) +
  theme_paper() +
  theme(strip.placement  = "outside",
        legend.position  = "bottom",
        legend.key.width = unit(2.4, "lines"),
        axis.title.x     = element_text(size = 22),
        axis.title.y     = element_text(size = 26),
        axis.text        = element_text(size = 14),
        legend.text      = element_text(size = 14),
        strip.text       = element_text(face = "bold", size = 14)) +
  guides(color    = guide_legend(nrow = 1),
         linetype = guide_legend(nrow = 1))

ggsave("comparing_fcr_and_conditional.pdf", label_panels(p), height = 7, width = 12)
cat("Wrote comparing_fcr_and_conditional.pdf\n")

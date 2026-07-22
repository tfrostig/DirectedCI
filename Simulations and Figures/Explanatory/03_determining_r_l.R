## Minimal-effect-size as a function of r_l for marginal vs conditional settings.
## Output: determining_r_l.pdf

if (!exists("FIGURE_MODE")) FIGURE_MODE <- "slow"

suppressMessages({
  devtools::load_all("../..")
  library(dplyr); library(ggplot2)
})
source("../_shared/colors.R")
source("../_shared/theme.R")

l_1_finder_left_of_crit <- getFromNamespace("l_1_finder_left_of_crit", "DirectedCI")

alpha      <- 0.05
ct         <- 1.96
switch_val <- 0
r_l_seq    <- seq(1, 2, 0.01)

# Marginal: upper bound of the AR at theta = 0
ar_func <- function(r_l) dp_marginal_ar(0, r_l, 1, switch_val, alpha)$ar[4]
min_val <- data.frame(r_l = r_l_seq,
                      min_val = sapply(r_l_seq, ar_func),
                      ct = NA, type = "Marginal")

# Conditional: l_1 finder for two ct values
minimal_val <- function(r, ct) l_1_finder_left_of_crit(0 - 1e-6, r, ct, alpha)[2]

ct_small <- data.frame(r_l = r_l_seq,
                       min_val = sapply(r_l_seq, minimal_val, ct = 1.96),
                       ct = 1.96, type = "Conditional")
ct_large <- data.frame(r_l = r_l_seq,
                       min_val = sapply(r_l_seq, minimal_val, ct = 4.9),
                       ct = 4.9, type = "Conditional")

plot_df <- bind_rows(min_val, ct_small, ct_large) %>%
  mutate(
    ct = ifelse(is.na(ct), "No Selection", paste("c =", ct)),
    type = factor(type, levels = c("Marginal", "Conditional"), ordered = TRUE)
  )

colors_setting <- c(Marginal = "#D55E00", Conditional = "#009E73")

p <- ggplot(filter(plot_df, ct != "c = 4.9"),
            aes(y = min_val, x = r_l, color = type, linetype = ct)) +
  geom_line() +
  geom_vline(xintercept = 1.3, linetype = "dashed") +
  scale_color_manual(values = colors_setting) +
  facet_wrap(~ type, ncol = 2) +
  ylab("Upper bound of the AR at 0") +
  xlab(bquote(r[~"-"])) +
  labs(color = "Setting", linetype = "Selection Threshold") +
  theme_paper() +
  theme(legend.position = "bottom", legend.box = "vertical")

ggsave("determining_r_l.pdf", p, height = 5, width = 12)
cat("Wrote determining_r_l.pdf\n")

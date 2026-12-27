library(ggplot2)
source("../_shared/theme.R")
density_at <- getFromNamespace("pdf_one_sided_tn", "DirectedCI")
invert <- getFromNamespace("find_shortest_onesided_ci", "DirectedCI")
ct <- 1.96
y <- seq(ct + 0.01, 5.5, by = 0.01)
curve_data <- function(mu) data.frame(y, theta = factor(mu), density = density_at(y, mu, ct = ct))
dens <- do.call(rbind, lapply(c(-2, 1, 3), curve_data))
left <- ggplot(dens, aes(y, density, colour = theta, linetype = theta)) +
  geom_line(linewidth = 1) + labs(x = "Y", y = "Conditional density",
    colour = expression(theta), linetype = expression(theta)) +
  scale_colour_manual(values = c("#2166ac", "#008576", "#bb4019")) +
  theme_paper() + theme(legend.position = "bottom")
bounds <- vapply(y, invert, numeric(2), ct = ct)
ci <- rbind(data.frame(y, lo = bounds[1, ], hi = bounds[2, ], method = "Conditional"),
            data.frame(y, lo = y - qnorm(.975), hi = y + qnorm(.975), method = "Unadjusted"))
right <- ggplot(ci, aes(x = y, colour = method, linetype = method)) +
  geom_hline(yintercept = 0, colour = "grey65") +
  geom_line(aes(y = lo), linewidth = 1) + geom_line(aes(y = hi), linewidth = 1) +
  scale_colour_manual(values = c("#2166ac", "#bb4019")) +
  labs(x = "Y", y = expression(theta), colour = NULL, linetype = NULL) +
  coord_cartesian(ylim = c(-10, 8)) + theme_paper() + theme(legend.position = "bottom")
panels <- cowplot::plot_grid(left, right, labels = c("A", "B"), align = "h")
ggsave("one_sided_selection.pdf", panels, width = 12, height = 6)

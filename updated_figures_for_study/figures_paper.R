devtools::load_all('..')
library(dplyr)
library(tidyr)
library(ggplot2)
library(glue)
library(cowplot)

# Helper: combine plots side-by-side with shared legend at bottom
combine_plots <- function(p1, p2, labels = c("A", "B"), nrow_plots = 1,
                          rel_widths = c(1, 1), rel_heights_legend = c(1, 0.08)) {
  # Extract legend from the plot that has one
  legend <- NULL
  tryCatch({
    legend <- cowplot::get_legend(p2 + theme(legend.position = "bottom"))
  }, error = function(e) {})

  p1_noleg <- p1 + theme(legend.position = "none")
  p2_noleg <- p2 + theme(legend.position = "none")

  plots_row <- cowplot::plot_grid(p1_noleg, p2_noleg,
                                  labels = labels, nrow = nrow_plots,
                                  align = if (nrow_plots == 1) "h" else "v",
                                  rel_widths = rel_widths)
  if (!is.null(legend)) {
    cowplot::plot_grid(plots_row, legend, ncol = 1,
                       rel_heights = rel_heights_legend)
  } else {
    plots_row
  }
}

# Theme and settings -------------------------------------------------------

theme_paper <- function(base_size = 16) {
  theme_minimal(base_size = base_size) +
    theme(
      axis.title      = element_text(size = 18),
      axis.text        = element_text(size = 16),
      strip.text       = element_text(size = 16),
      legend.text      = element_text(size = 16),
      legend.key.size  = unit(1.5, "cm"),
      legend.position  = "bottom",
      legend.direction = "horizontal",
      legend.title     = element_blank()
    )
}

# functions
generate_ar <- function(mus, type = 'none', ar_func, ...) {
  ars <- NULL
  for (mu in mus) {
    ars <- rbind(ars,
                 ar_func(mu, ...))
  }
  ar_res <- data.frame('thetas' = mus,
                       'lower'  = ars[,1],
                       'upper'  = ars[,2],
                       'type'   = rep(type, nrow(ars)))
  return(ar_res)
}


generate_ci <- function(ys, type = 'none', ci_func, ...) {
  cis <- NULL
  for (y in ys) {
    res <- tryCatch(ci_func(y, ...), error = function(e) { return(c(NA, NA))})
    cis <- rbind(cis,
                 res)
  }
  cis <- data.frame('y'     = ys,
                    'lower' = cis[,1],
                    'upper' = cis[,2],
                    'type'  = rep(type, nrow(cis)))
  return(cis)
}


generate_ci_parallel <- function(ys, type = 'none', ci_func, ...) {
  require(parallel)
  numCores = detectCores()
  ys_split <- split(ys, cut(seq_along(ys), numCores, labels = FALSE))

  compute_ci <- function(y_values) {
    cis <- NULL
    for (y in y_values) {
      res <- ci_func(y, ...)
      cis <- rbind(cis, res)
    }
    cis
  }

  cl <- makeCluster(numCores - 3)
  envir <- environment(compute_ci)
  parallel::clusterExport(cl, varlist = ls(envir), envir = envir)

  results <- parLapply(cl, ys_split, compute_ci)
  stopCluster(cl)

  combined_results <- do.call(rbind, results)

  cis <- data.frame('y'     = ys,
                    'lower' = combined_results[,1],
                    'upper' = combined_results[,2],
                    'type'  = rep(type, length(ys)))
  return(cis)
}

# settings
alpha     <- 0.05
ct        <- qnorm(1 - alpha / 2)
color_vec <- c('Unadjusted' = '#d7191c', 'One-Sided' = '#000000',
               'dp+' = '#2b83ba', 'BY' = '#984EA3',
               'MP' = '#abdda4',
               'Conditional One-Sided' = 'black', 'FCR' = 'grey')
linetype_vec <- c('Unadjusted' = 'b', 'One-Sided' = 'a',
                  'dp+' = 'c', 'BY' = 'd',
                  'MP' = 'f', 'Conditional One-Sided' = 'g')
thetas    <- seq(-15, 15, 0.001)
ys        <- seq(-9, 9, 0.01)


# Figure 1 - AR and CI no selection ---------------------------------------

ar_mp  <- generate_ar(thetas, type = 'MP',
                      function(mu) mp_marginal_ar(mu, r=1.3)$ar[3:4])
ar_amp <- generate_ar(thetas, type = 'dp+',
                      function(mu) dp_marginal_ar(mu, r_l=1.3, r_u=1)$ar[3:4])
ar_std <- generate_ar(thetas, type = 'Unadjusted',
                      function(mu) shortest_marginal_ar(mu)$ar[3:4])

ars_marginal    <- bind_rows(ar_std, ar_mp, ar_amp)


ci_mp  <- generate_ci(ys, type = 'MP',
                      function(mu) mp_marginal_ci(mu, r=1.3, alpha=alpha))
ci_amp <- generate_ci(ys, type = 'dp+',
                      function(mu) dp_marginal_ci(mu, r_l=1.3, alpha=alpha))
ci_std <- generate_ci(ys, type = 'Unadjusted',
                      function(mu) c(mu + qnorm(alpha / 2), mu - qnorm(alpha / 2)))

cis_marginal    <- bind_rows(ci_std, ci_mp, ci_amp)


ars_marginal_plot <- ggplot(ars_marginal %>% filter(thetas < 6 & thetas > -6),
                            aes(x = thetas, col = type)) +
  geom_line(aes(y = lower), linewidth=1.1) +
  geom_line(aes(y = upper), linewidth=1.1) +
  xlab("Thetas") +
  ylab("AR") +
  scale_color_manual(name = '', values = color_vec) +
  theme_paper() +
  theme(legend.position = 'none')

cis_marginal_plot <- ggplot(cis_marginal,
                            aes(x = y, col = type)) +
  geom_line(aes(y = lower), linewidth=1.1) +
  geom_line(aes(y = upper), linewidth=1.1) +
  xlab("Y") +
  ylab(expression(theta)) +
  scale_color_manual(name = '', values = color_vec) +
  theme_paper() +
  xlim(c(-7, 7))


fig1 <- combine_plots(ars_marginal_plot, cis_marginal_plot, labels = c('A', 'B'))

ggsave('ar_ci_no_selection.pdf', fig1, height = 8, width = 12)



# Figure -  Explanatory AR  --------------------------------------------------------

r_l       <- 1.5
r_u       <- 1
ar_func   <- function(theta) dp_marginal_ar(theta, r_l, r_u, switch_val=0,
                                      alpha=0.4)
exp_theta <- c(-seq(10^-16, 2.25, 10^-3), 0, seq(10^-16, 1.2, 10^-3))


ar_mp    <- generate_ar(exp_theta, type = 'dp+',
                        function(mu) ar_func(mu)$ar[3:4])

ar_mp  <- ar_mp %>%
  mutate(sign = case_when(thetas <  0 ~ 'Negative',
                          thetas == 0 ~ 'Zero',
                          thetas >  0 ~ 'Positive'))

## creating the segments
seg_0 <- c(ar_func(0)$ar[3], ar_func(10^-16)$ar[3])
seg_1 <- c(ar_func(0)$ar[4], ar_func(10^-16)$ar[4])


ci_func  <- function(y)  dp_marginal_ci(y, r_l=r_l, alpha=0.4)


f    <- function(theta) ar_func(theta)$ar[4] + 0.35
cut1 <- uniroot(f, c(-0.75, -0.5))$root
cut2 <- uniroot(f, c(-1, -0.75))$root



ars_marginal_plot <- ggplot(ar_mp,
                            aes(x     = thetas,
                                group = sign)) +

  geom_line(aes(y = lower), linewidth=1.1) +
  geom_line(aes(y = upper), linewidth=1.1) +

  geom_point(data = ar_mp %>%
               filter(sign == 'Zero'),
             aes(y = lower, x = thetas)) +
  geom_point(data = ar_mp %>%
               filter(sign == 'Zero'),
             aes(y = upper, x = thetas)) +

  ## contains / not contains 0
  geom_segment(aes(x = 0, xend = 0, y = seg_0[1], yend = seg_0[2]),
               linetype = 'dashed') +
  geom_segment(aes(x = 0, xend = 0, y = seg_1[1], yend = seg_1[2]),
               linetype = 'dotted') +

  ## CIs
  geom_segment(aes(x = 0, xend = 1.191, y = 0.35, yend = 0.35),
               linetype = 'dotted', col = '#2b83ba') +

  geom_segment(aes(x = -2.091621, xend = 0, y = -1.25, yend = -1.25),
               linetype = 'dashed', col = '#2b83ba') +

  geom_segment(aes(x = -1.191, xend = 0.491, y = -0.35, yend = -0.35),
               linetype = 'solid') +

  # cut segments
  geom_segment(aes(x = -1.191, xend = cut2, y = -0.35, yend = -0.35),
               linetype = 'solid', col = '#2b83ba',
               size = 1.25) +
  geom_segment(aes(x = cut2, xend = cut1, y = -0.35, yend = -0.35),
               linetype = 'solid', col = '#2b83ba',
               size = 0.5) +
  geom_segment(aes(x = cut1, xend = 0.491, y = -0.35, yend = -0.35),
               linetype = 'solid', col = '#2b83ba',
               size = 1.25) +


  xlab(expression(theta)) +
  ylab("Y") +
  labs(col = "", linetype = "") +
  scale_color_manual(name = '', values = color_vec) +
  scale_linetype_discrete(name = '',
                          labels = linetype_vec) +
  guides(linetype = 'none') +
  theme_paper() +
  theme(legend.position = 'none')
ars_marginal_plot

ggsave('explained_ci.pdf', height=4, width=6)


# Figure 2 - CI AR - One-Sided --------------------------------------------

density_y <- seq(1.96, 6, 0.01)
density_plots <-
  bind_rows(data.frame(
    'theta'   = -2,
    'y'       = density_y,
    'density' = pdf_one_sided_tn(density_y,
                                 mu = -2, sigma = 1, ct = 1.96)),
    data.frame(
      'theta'   = 1,
      'y'       = density_y,
      'density' = pdf_one_sided_tn(density_y,
                                   mu = 1, sigma = 1, ct = 1.96)),
    data.frame(
      'theta'   = 3,
      'y'       = density_y,
      'density' = pdf_one_sided_tn(density_y,
                                   mu = 3, sigma = 1, ct = 1.96))
  )

density_plots <- density_plots %>% mutate(Theta = as.factor(theta))

dens_plots <- ggplot(density_plots,
                     aes(y = density, x = y, linetype = Theta, fill = Theta)) +
  geom_line(size=1.05) +
  labs(col = "", linetype = "") +
  ylab('Density') +
  xlab('Y') +
  theme_paper() +
  xlim(c(1.97, 5.5))


cis_one_side <- generate_ci(ys[ys > 1.96], type = 'Conditional One-Sided',
                            function(y) find_shortest_onesided_ci(y, p = 0.05, sigma=1, ct=qnorm(0.975)))
cis_shortest <- generate_ci(ys[ys > 1.96], type = 'Unadjusted',
                            function(y) shortest_conditional_ci(y, alpha=0.05, ct=qnorm(0.975)))
ci_std       <- generate_ci(ys[ys > 1.96], type = 'Unadjusted',
                            function(mu) c(mu + qnorm(alpha / 2), mu - qnorm(alpha / 2)))

cis  <- bind_rows(ci_std, cis_one_side)

cis_plot <- ggplot(cis ,
                   aes(x = y, col = type)) +
  geom_line(aes(y = lower), linewidth=0.75) +
  geom_line(aes(y = upper), linewidth=0.75) +
  xlab("Y") +
  ylab(expression(theta)) +
  labs(col = "", linetype = "") +
  scale_color_manual(name = '', values = color_vec) +
  scale_linetype_manual(name = '', values = linetype_vec) +
  guides(linetype = 'none') +
  xlim(c(1.96, 5)) +
  ylim(c(-4, 8)) +
  theme_paper()


cowplot::plot_grid(dens_plots, cis_plot, ncol=2)

ggsave('one_sided_selection.pdf', height=8, width=12)


# Figure 3 - Conditional CIs ----------------------------------------------

plot_ar <- function(ar_df, r_l, r_u) {
  theta_tilde_1_up   <- tryCatch(find_tilde_1(ct, r_u, alpha), error = function(e) theta_1_finder(ct, alpha))
  theta_tilde_1_down <- -find_tilde_1(ct, r_l, alpha)

  ar_df %>%
    ggplot(aes(x = thetas, col = type, linetype = type)) +
    geom_line(aes(y = lower), linewidth=1) +
    geom_line(aes(y = upper), linewidth=1) +
    geom_vline(xintercept = c(theta_tilde_1_down, theta_tilde_1_up),
               alpha = 1, col = 'black') +
    xlab("Mus") +
    ylab("Acceptance Region") +
    scale_color_manual(name = '', values = color_vec) +
    labs(col = "", linetype = "") +
    guides(linetype = 'none') +
    theme_paper()
}


plot_ci <- function(cis, r_l=NULL, r_u=NULL) {
  eps          <- 10^-9

  if (is.null(r_l) & is.null(r_u)) {
    alpha_val = 0
    c1 <- -Inf; c2 <- -ct; c3 <- -ct; c4 <- -ct
    c5 <- ct; c6 <- ct; c7 <- ct; c8 <- Inf

    df_limits <- data.frame('limits' = c(c1, c2, c3, c4, c5, c6, c7, c8),
                            'values' = c(0, 0, 0, 0, 0, 0, 0, 0))

  } else {
    alpha_val = 0.75
    shortest_ar  <- shortest_conditional_ar(0, ct, alpha)

    theta_tilde_1_up   <- tryCatch(find_tilde_1(ct, r_u, alpha), error = function(e) theta_1_finder(ct, alpha))
    theta_tilde_1_down <- -find_tilde_1(ct, r_l, alpha)
    # critical values
    c1 <- l_2_finder_left_of_crit(theta_tilde_1_down - eps, r_l, ct, alpha)[1]
    c2 <- l_1_finder_left_of_crit(switch_val-eps, r_l, ct, alpha)[1]
    c3 <- min(shortest_ar$ar, na.rm = TRUE)
    c4 <- l_1_finder_right_of_crit(switch_val+eps, r_u, ct, alpha)[1]
    c5 <- l_1_finder_left_of_crit(switch_val-eps, r_l, ct, alpha)[2]
    c6 <- max(shortest_ar$ar, na.rm = TRUE)
    c7 <- l_1_finder_right_of_crit(switch_val+eps, r_u, ct, alpha)[2]
    c8 <- l_2_finder_right_of_crit(theta_tilde_1_up + eps, r_u, ct, alpha)[2]


    df_limits <- data.frame('limits' = c(c1, c2, c3, c4, c5, c6, c7, c8),
                            'values' = c(dp_conditional_ci(c1, ct=ct, r=r_l, alpha=alpha)[2],
                                         dp_conditional_ci(c2, ct=ct, r=r_l, alpha=alpha)[2],
                                         dp_conditional_ci(c3, ct=ct, r=r_l, alpha=alpha)[2],
                                         dp_conditional_ci(c4, ct=ct, r=r_u, alpha=alpha)[2],
                                         dp_conditional_ci(c5, ct=ct, r=r_l, alpha=alpha)[1],
                                         dp_conditional_ci(c6, ct=ct, r=r_u, alpha=alpha)[1],
                                         dp_conditional_ci(c7, ct=ct, r=r_u, alpha=alpha)[1],
                                         dp_conditional_ci(c8, ct=ct, r=r_u, alpha=alpha)[1]))
  }

  # Plot the confidence interval
  ggplot(cis, aes(x = y)) +
    geom_line(data=subset(cis, y < c6 & y < ct), aes(y = lower, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y < c6 & y > ct), aes(y = lower, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y > c7), aes(y = lower, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y > c6 & y < c7), aes(y = lower, linetype = type, col = type), linewidth=0.85,
              linetype = '11') +

    geom_line(data=subset(cis, y > ct), aes(y = upper, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y < c2 & y < -ct), aes(y = upper, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y > c3 & y < -ct), aes(y = upper, linetype = type, col = type),  linewidth=0.85) +
    geom_line(data=subset(cis, y > c2 & y < c3), aes(y = upper, linetype = type, col = type), linewidth=0.85,
              linetype = '11') +
    geom_segment(data=df_limits,
                 aes(y=-10,
                     yend = values,
                     x=limits,
                     xend=limits),
                 col = 'grey', alpha = alpha_val) +
    geom_vline(xintercept=c(-ct, ct)) +
    xlab("Y") +
    ylab(expression(theta)) +

    scale_color_manual(name = '', values = color_vec) +
    guides(linetype = 'none') +
    theme_paper()
}

## Parameters
switch_val <- 0
ct         <- 1.96
alpha      <- 0.05
thetas     <- seq(-3, 3, 0.01)

### ARS
ar_srt <- generate_ar(thetas, type = 'Unadjusted',
                      function(theta) range(shortest_conditional_ar(theta, ct=ct, alpha=alpha)$ar, na.rm=TRUE))

ar_prt <- generate_ar(thetas, type = 'MP',
                      function(theta) range(mp_conditional_ar(theta, ct=ct, r=1.3, alpha=alpha)$ar, na.rm=TRUE))

ar_new <- generate_ar(thetas, type = 'dp+',
                      function(theta) range(dp_conditional_ar(theta, ct=ct, r=1.3, alpha=alpha)$ar, na.rm=TRUE))


ars_conditional <- bind_rows(ar_srt, ar_prt, ar_new)

### CIs
ys <- c(seq(-5, -ct - 0.01, 0.01), seq(ct + 0.01, 5, 0.01))

ci_srt <- generate_ci(ys, type='Unadjusted',
                      function(y) shortest_conditional_ci(y, ct=ct, alpha=alpha))

ci_cmp <- generate_ci(ys, type = 'MP',
                      function(y) mp_conditional_ci(y, ct=ct, r=1.3, alpha=alpha))

ci_new <- generate_ci(ys, type = 'dp+',
                      function(y) dp_conditional_ci(y, ct=ct, r=1.3, alpha=alpha))

cis_conditional <- bind_rows(ci_srt, ci_cmp, ci_new)

fig3 <- combine_plots(plot_ar(ars_conditional, r_l=1.3, r_u=1), plot_ci(cis_conditional),
                       labels = c('A', 'B'))

ggsave('ar_ci_conditional.pdf', fig3, height = 8, width = 12)




# Figure - Joint CIs ------------------------------------------------------

plot_ci <- function(cis, ct, alpha_val = 0.75) {

  ggplot(cis, aes(x = y)) +
    # above below / the thresholds
    geom_line(data=subset(cis, y < -ct), aes(y = lower, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y > ct), aes(y = lower, linetype = type, col = type), linewidth=0.85) +

    geom_line(data=subset(cis, y < -ct), aes(y = upper, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y > ct), aes(y = upper, linetype = type, col = type), linewidth=0.85) +


    geom_line(data=subset(cis, y < ct & y > -ct), aes(y = upper, linetype = type, col = type), linewidth=0.85) +
    geom_line(data=subset(cis, y < ct & y > -ct), aes(y = lower, linetype = type, col = type), linewidth=0.85) +


    xlab("Y") +
    ylab(expression(theta)) +
    scale_color_manual(name = '', values = color_vec) +
    guides(linetype = 'none') +
    theme_paper()
}


all_ars <- bind_rows(ars_marginal %>% mutate(setting = 'Marginal'),
                     ars_conditional %>%
                       mutate(setting = 'Conditional')) %>%
  mutate(metric = 'AR',
         setting = factor(setting,
                          levels = c('Marginal', 'Conditional'),
                          ordered = TRUE))



all_cis <- bind_rows(cis_marginal %>% mutate(setting = 'Marginal'),
                     cis_conditional %>% mutate(setting = 'Conditional')) %>%
  mutate(metric = 'CI',
         setting = factor(setting,
                          levels = c('Marginal', 'Conditional'),
                          ordered = TRUE))

ar_plot_combined <-
  all_ars %>%
  ggplot(aes(x = thetas, col = type, linetype = type)) +

  geom_line(data = all_ars %>% filter(lower <= -1.96, setting == 'Conditional'),
            aes(y = lower), linewidth=1) +
  geom_line(data = all_ars %>% filter(upper <= -1.96, setting == 'Conditional'),
            aes(y = upper), linewidth=1) +

  geom_line(data = all_ars %>% filter(upper >= 1.96, setting == 'Conditional'),
            aes(y = upper), linewidth=1) +
  geom_line(data = all_ars %>% filter(lower >= 1.96, setting == 'Conditional'),
            aes(y = lower), linewidth=1) +

  geom_line(data = all_ars %>% filter(setting == 'Marginal'), aes(y = lower),
            linewidth=1) +
  geom_line(data = all_ars %>% filter(setting == 'Marginal'), aes(y = upper),
            linewidth=1) +
  scale_color_manual(name = '', values = color_vec) +
  labs(col = "", linetype = "") +
  guides(linetype = 'none') +
  theme_paper() +
  facet_grid(setting ~ .) +
  xlim(c(-3, 3)) +
  ylim(c(-7, 7)) +
  ylab('Y') +
  theme(strip.text.y = element_blank()) +
  xlab(expression(theta)) +
  theme(panel.border = element_rect(color = "grey", fill = NA, size = 1),
        strip.text = element_text(face = "bold"))

ci_plot_combined <- plot_ci(
  all_cis %>%
    mutate(setting = factor(setting,
                            levels = c("Marginal", "Conditional"), ordered = TRUE),
           ct = 1.96)) +
  facet_grid(setting ~ .) +
  ylab(expression(theta)) +
  xlim(c(-5, 5)) +
  ylim(c(-10, 10)) +
  theme(panel.border = element_rect(color = "grey", fill = NA, size = 1),
        strip.text = element_text(face = "bold"))

fig_all <- combine_plots(ar_plot_combined, ci_plot_combined,
                          labels = c('Acceptance Region', 'Confidence Interval'))

ggsave('ar_ci_all.pdf', fig_all, height = 8, width = 12)


# Table 1  ----------------------------------------------------------------

alpha <- 0.05
r     <- r_l <- 1.3
r_u   <- 1
switch_val <- 0

## Marginal setting

### standard
standard <- c(qnorm(alpha / 2), qnorm(alpha / 2), qnorm(alpha / 2),
              qnorm(1 - alpha / 2), qnorm(1 - alpha / 2), qnorm(1 - alpha / 2))

### MP
len       <- function(beta) qnorm(1 - (alpha - beta)) - qnorm(beta)
find_beta <- function(beta) len(beta) - r * 2 * qnorm(1 - alpha / 2)
beta      <- uniroot(find_beta, c(alpha / 2, alpha), tol = .Machine$double.eps)$root

z_long  <- qnorm(1 - (alpha - beta))
z_short <- qnorm(1 - beta)

mp <- c(-z_long, qnorm(alpha / 2), -z_short,
        -z_long, qnorm(alpha / 2), -z_short)

### PP
ar_func <- function(theta) dp_marginal_ar(theta, r_l, r_u, switch_val=0, alpha)

c1 <- ar_func(switch_val - 10^-16)$ar[3]
c2 <- ar_func(switch_val + 10^-16)$ar[3]
c3 <- ar_func(switch_val - 10^-16)$ar[4]
c4 <- ar_func(switch_val + 10^-16)$ar[4]

pp <- c(c1, c2, c2,
        c3, c4, c4)

### Conditional setting
ct     <- 1.96

srt_cond <- function(y) shortest_conditional_ci(y, ct=ct, alpha=alpha)[1]
short_0  <- uniroot(srt_cond, c(2, 5))$root

shortest <- c(-short_0, -short_0, -short_0,
              short_0, short_0, short_0)

### Modified Pratt
Q <- function(theta) 1 - pnorm(ct + theta) + 1 - pnorm(ct - theta)
theta1 <- theta_1_finder(ct, alpha)
f <- function(theta) pnorm( ct + r * shortest_conditional_ar(theta,ct,alpha)$length - theta ) - pnorm( ct - theta ) - (1 - alpha) *  Q(theta)
thetatilde1 <- uniroot(f,c(0,theta1)) $ root
zalphahalf <- qnorm( 1 - .5 * alpha * Q(0) )
lzero <- shortest_conditional_ar(0,ct,alpha)$length
f <- function(x) 1 - pnorm(x) + 1 - pnorm(2 * ct + r * lzero - x) - 2 * alpha * (1 - pnorm(ct))
xtilde1 <- uniroot(f,c(ct,zalphahalf))$root
xtilde2 <- uniroot(f,c(zalphahalf,ct + r * 2 * qnorm(1 - alpha / 2)))$root

cond_mp <- c(-xtilde2, -zalphahalf, -xtilde1,
             xtilde1, zalphahalf, xtilde2)

### PP conditional
eps <- 10^-9
theta_tilde_1_up   <- tryCatch(find_tilde_1(ct, r_u, alpha), error = function(e) theta_1_finder(ct, alpha))
theta_tilde_1_down <- -find_tilde_1(ct, r_l, alpha)
shortest_ar        <- shortest_conditional_ar(switch_val, ct, alpha)

# critical values
c1 <- l_2_finder_left_of_crit(theta_tilde_1_down - eps, r_l, ct, alpha)[1]
c2 <- l_1_finder_left_of_crit(switch_val-eps, r_l, ct, alpha)[1]
c3 <- min(shortest_ar$ar, na.rm = TRUE)
c4 <- l_1_finder_right_of_crit(switch_val+eps, r_u, ct, alpha)[1]


c5 <- l_1_finder_left_of_crit(switch_val-eps, r_l, ct, alpha)[2]
c6 <- max(shortest_ar$ar, na.rm = TRUE)
c7 <- l_1_finder_right_of_crit(switch_val+eps, r_u, ct, alpha)[2]

cpp <- c(c2, c3, c4,
         c5, c6, c7)


critical_values_df <- data.frame('name' = c('UB < 0', 'theta < 0', 'theta <= 0',
                                            'theta >= 0', 'theta > 0', 'LB > 0'),
                                 'standard' = standard,
                                 'MP' = mp,
                                 'dp+' = pp,

                                 'standard' = shortest,
                                 'CMP' = cond_mp,
                                 'CPP' = cpp)

write.csv(critical_values_df %>% mutate_if(is.numeric, round, 2), 'table_1_critical_values.csv')




# Figure 6 - Minimal Effect Size  -----------------------------------------
alpha <- 0.05
ct    <- 1.96
r_l   <- seq(1, 2, 0.01)


# marginal setting
ar_func <- function(r_l) dp_marginal_ar(0, r_l, 1, switch_val, alpha)$ar[4]
minimal_val_determine <- sapply(r_l, ar_func)

min_val <- data.frame('r_l'      = r_l,
                      'min_val' = minimal_val_determine,
                      'ct'      = NA,
                      'type'    = 'Marginal')


# conditional setting
minimal_val <- function(r, ct)  l_1_finder_left_of_crit(0 - 10^-6, r, ct, alpha)[2]

minimal_val_determine <- sapply(r_l, minimal_val, ct = 1.96)
ct_small <- data.frame('r_l'     = r_l,
                       'min_val' = minimal_val_determine,
                       'ct'      = 1.96,
                       'type'    = 'Conditional')

minimal_val_determine <- sapply(r_l, minimal_val, ct = 4.9)

ct_large <- data.frame('r_l'     = r_l,
                       'min_val' = minimal_val_determine,
                       'ct'      = 4.9,
                       'type'    = 'Conditional')



plot_df <- bind_rows(min_val, ct_small, ct_large)

# change ct value
plot_df$ct <- as.character(plot_df$ct)
plot_df$ct <- ifelse(is.na(plot_df$ct), '', paste('c =', plot_df$ct))
plot_df <- plot_df %>%
  mutate(type = factor(type, levels = c('Marginal', 'Conditional'), ordered = TRUE))

colors <- c(Marginal = "#D55E00", Conditional = "#009E73")


plot_df$ct[plot_df$ct == ''] <- 'No Selection'

ggplot(plot_df %>%
         filter(ct != 'c = 4.9'),
       aes(y = min_val, x = r_l, color=type, linetype=ct)) +
  geom_line() +
  geom_vline(xintercept = c(1.3), linetype = 'dashed') +
  scale_color_manual(values = colors) +
  ylab('Upper bound of the AR at 0') +
  xlab(bquote(r[~"-"])) +
  labs(color = "Setting", linetype = "Selection Threshold") +
  facet_wrap(~ type, ncol = 2) +
  theme_paper() +
  theme(legend.position = 'bottom',
        legend.box = 'vertical')


ggsave('determining_r_l.pdf', height = 5, width = 12)

# Figure  - Epsilon vs r_l  --------------------------------------------------

alpha <- 0.05
ct    <- 1.96
r_l   <- seq(1, 2, 0.001)


# marginal setting
ar_func <- function(r_l) dp_marginal_ar(0, r_l, 1, switch_val, alpha)$beta
beta <- sapply(r_l, ar_func)

plot_beta_df <- data.frame(
  r_l = r_l,
  beta = beta
)

# Plot: Beta vs r_l
ggplot(plot_beta_df, aes(y = r_l, x = beta)) +
  geom_line(color = "steelblue") +
  xlab(bquote(epsilon)) +
  ylab("Acceptance Region Inflation") +
  theme_paper() +
  theme(
    legend.position = "bottom",
    legend.box = "vertical"
  )

ggsave('epsilon_vs_r.pdf', height = 5, width = 7)


# Figure 4 - Simulation  --------------------------------------------------
eps <- 10^-16

summarise_cis <- function(cis, mus, eps=10^-3, mu_cut_off=0) {
  r   <- ncol(cis)
  v   <- sum(!( (cis[1, ,drop=FALSE] < mus) & (cis[2, ,drop=FALSE] > mus)) )
  fdp <- v / r
  # finding sign
  find_sign  <- (0 < mus) * (cis[1,] <= mus & cis[1, ] >= 0) + (0 > mus) * (cis[2, ] >= mus & cis[2,] <= 0)
  find_sign  <- sum(find_sign)
  power_sign <- find_sign / r

  pos_mu <- sum(mus > 0)
  neg_mu <- sum(mus < 0)

  find_sign_pos_no_cover <- sum((0 < mus) * (cis[1, ] >= 0))
  find_sign_neg_no_cover <- sum((0 > mus) * (cis[2,] <= 0))

  find_sign_pos_cover <- sum( (0 < mus) * (cis[1,] <= mus & cis[1, ] >= 0))
  find_sign_neg_cover <- sum((0 > mus) * (cis[2, ] >= mus & cis[2,] <= 0))

  # Strong Sign Determination
  find_ssd_pos_cover <- sum( (mu_cut_off < mus) * (cis[1,] <= mus & cis[1, ] > eps))
  find_ssd_neg_cover <- sum((-mu_cut_off > mus) * (cis[2, ] >= mus & cis[2,] < eps))


  # How centered the CI is?
  ci_center     <- (cis[2, ] + cis[1, ]) / 2
  pos_symmetric <- sum((ci_center - mus) * (mus > mu_cut_off))
  neg_symmetric <- sum((ci_center - mus) * (mus < -mu_cut_off))

  # Length
  pos_len <- mean((cis[2, ] - cis[1, ]) * (mus > mu_cut_off))
  neg_len <- mean((cis[2, ] - cis[1, ]) * (mus < mu_cut_off))

  return(c('FDR'              = fdp,
           'wsd_cover'        = (find_sign_pos_cover + find_sign_neg_cover) / (pos_mu + neg_mu),
           'wsd_no_cover'     = (find_sign_pos_no_cover + find_sign_neg_no_cover) / (pos_mu + neg_mu),
           'wsd_pos_no_cover' = find_sign_pos_no_cover / pos_mu,
           'wsd_neg_no_cover' = find_sign_neg_no_cover / neg_mu,
           'wsd_pos_cover'    = find_sign_pos_cover / pos_mu,
           'wsd_neg_cover'    = find_sign_neg_cover / neg_mu,
           'ssd_pos_cover'    = find_ssd_pos_cover / (sum(mu_cut_off < mus)),
           'ssd_neg_cover'    = find_ssd_neg_cover / (sum(-mu_cut_off > mus)),
           'pos_symmetric'    = pos_symmetric / (sum(mu_cut_off < mus)),
           'neg_symmetric'    = neg_symmetric  / (sum(-mu_cut_off > mus)),
           'pos_len'          = pos_len,
           'neg_len'          = neg_len))
}

## Parameters


sample_truncated_normal <- function(n, mu, b) {
  u <- runif(n, 0, 1)
  f <- function(y, x) cdf_tn_outer(y, mu = mu, b = b) - x
  r <- c()
  for (i in 1:n) {
    r <- c(r, uniroot(f, c(-12, 12), x = u[i], tol = 0.0001)$root)
  }
  return(r)
}

n           <- 10
ct          <- 1.96
mus_all     <-rep(seq(-4, 4, 0.05), n)
x           <- mus_all + rnorm(length(mus_all))

ys          <- sapply(mus_all, sample_truncated_normal, n=1, b=1.96)
mus         <- mus_all



# generate cis - conditional
shortest_ar       <- shortest_conditional_ar(0, ct, alpha)

closed_val_mp_neg <- c(min(shortest_ar$ar, na.rm = TRUE),
                       l_1_finder_right_of_crit(0, 1.3, ct, alpha)[1])
closed_val_mp_pos <- sort(-closed_val_mp_neg)

closed_val_pp_neg <- c(-l_1_finder_right_of_crit(0, 1.3, ct, alpha)[2],
                       min(shortest_ar$ar, na.rm = TRUE))


ci_srt <- generate_ci(ys, type='Unadjusted',
                      function(y) shortest_conditional_ci(y, ct=ct, alpha=alpha))

ci_cmp <- generate_ci(ys, type = 'MP',
                      function(y) mp_conditional_ci(y, ct=ct, r=1.3, alpha=alpha)) %>%
  mutate(upper = case_when(upper == 0 & !(y > closed_val_mp_neg[1] & y < closed_val_mp_neg[2]) ~ upper - eps,
                           TRUE ~ upper),
         lower = case_when(lower == 0 & !(y > closed_val_mp_pos[1] & y < closed_val_mp_pos[2]) ~ lower + eps,
                           TRUE ~  lower))

ci_new <- generate_ci(ys, type = 'dp+',
                      function(y) dp_conditional_ci(y, ct=ct, r=1.3, alpha=alpha)) %>%
  mutate(upper = case_when(upper == 0 & !(y > closed_val_pp_neg[1] & y < closed_val_pp_neg[2]) ~ upper - eps,
                           TRUE ~ upper),
         lower = case_when(lower == 0 ~ lower + eps,
                           TRUE ~ lower))


# generate cis - marginal
r         <- 1.3
len       <- function(beta) qnorm(1 - (alpha - beta)) - qnorm(beta)
find_beta <- function(beta) len(beta) - r * 2 * qnorm(1 - alpha / 2)
beta      <- uniroot(find_beta, c(alpha / 2, alpha), tol = .Machine$double.eps)$root

z_long  <- qnorm(1 - (alpha - beta))
z_short <- qnorm(1 - beta)


closed_val_mp_neg <- c(-qnorm(1 - alpha / 2),
                       -z_short)
closed_val_mp_pos <- sort(-closed_val_mp_neg)

closed_val_pp_neg <- c(-l_1_finder_right_of_crit(0, 1.3, ct, alpha)[2],
                       -qnorm(1 - alpha / 2))


ci_mp  <- generate_ci(x, type = 'MP',
                      function(mu) mp_marginal_ci(mu, r=1.3, alpha=alpha)) %>%
  mutate(upper = case_when(upper == 0 & !(y > closed_val_mp_neg[1] & y < closed_val_mp_neg[2]) ~ upper - eps,
                           TRUE ~ upper),
         lower = case_when(lower == 0 & !(y > closed_val_mp_pos[1] & y < closed_val_mp_pos[2]) ~ lower + eps,
                           TRUE ~  lower))

ci_amp <- generate_ci(x, type = 'dp+',
                      function(mu) dp_marginal_ci(mu, r_l=1.3, alpha=alpha)) %>%
  mutate(upper = case_when(upper == 0 & !(y > closed_val_pp_neg[1] & y < closed_val_pp_neg[2]) ~ upper - eps,
                           TRUE ~ upper),
         lower = case_when(lower == 0 ~ lower + eps,
                           TRUE ~ lower))


ci_std <- generate_ci(x, type = 'Unadjusted',
                      function(mu) c(mu + qnorm(alpha / 2), mu - qnorm(alpha / 2)))


## Add relevant parameters
conditional_ci_list <- list(ci_srt, ci_cmp, ci_new) %>%
  lapply(., function(x) x %>% mutate('Y' = ys, 'Mus' = mus_all))

marginal_ci_list <- list(ci_std, ci_mp, ci_amp) %>%
  lapply(., function(r) r %>% mutate('Y' = x, 'Mus' = mus_all))


## Arrange data
marginal_cis <- bind_rows(marginal_ci_list)%>%
  mutate(is_positive = Y >= 0,
         side = NA,
         side = replace(side, is_positive, '> 0'),
         side = replace(side, !is_positive, '< 0'),
         setting = 'Marginal')

conditional_cis <- bind_rows(conditional_ci_list) %>%
  mutate(is_positive = Y >= 0,
         side = NA,
         side = replace(side, is_positive, '> 0'),
         side = replace(side, !is_positive, '< 0'),
         setting = 'Conditional')

all_cis <- bind_rows(marginal_cis, conditional_cis)

## Plotting
summary_plot <-
  all_cis %>%
  mutate(setting = factor(setting,
                          levels = c("Marginal", "Conditional"), ordered = TRUE)) %>%
  ggplot(aes(x=Y, color=type, linetype = type)) +
  geom_point(data = all_cis %>% filter(type == 'Unadjusted'),
             aes(y = Mus, x=Y),
             color = 'grey', alpha = 0.2) +
  geom_line(aes(y = lower), linewidth = 1.2) +
  geom_line(aes(y = upper), linewidth = 1.2) +
  facet_grid(setting ~ side, scales = 'free') +
  scale_color_manual(name = '', values = color_vec) +
  guides(linetype = 'none') +
  theme_paper() +
  ylab('True Effect') +
  xlab('Estimate')


ggsave('simulation_ci_result.pdf', height=8, width =8)


## Summarising results
summary_df <- all_cis %>%
  group_by(type) %>%
  mutate(is_cover  = (lower < Mus) & (upper > Mus),
         SSD       = upper < 0 & Mus < 0 | lower > 0 & Mus > 0,
         WSD       = upper <= 0 & Mus < 0 | lower >= 0 & Mus > 0,
         length    = upper - lower,
         centering = abs((upper + lower) / 2 - Mus),
         minimal_effect = (Mus > 0 ) * lower + (Mus < 0) * upper,
         minimal_effect_1 = (lower > 0 ) * lower + (lower < 0) * upper,
         minimal_effect_2 = (y < 0 ) * upper + (y > 0) * lower)



summary_df_plot <- summary_df %>%
  select(-centering) %>%
  pivot_longer(cols = c(SSD, WSD, length, minimal_effect_2)) %>%
  mutate(name = case_when(name == 'SSD' ~ 'Sign \n Determination \n (Excluding 0)',
                          name == 'WSD' ~ 'Probability of Sign \n Determination',
                          name == 'length' ~ 'Length',
                          name == 'minimal_effect_2' ~ 'Minimal Effect \n Estimate'))


# Figure 8 - Simulation summary -------------------------------------------

plot_summary_sim <- function(df) {
  df %>%
    filter(name != 'Sign \n Determination \n (Excluding 0)') %>%
    group_by(Mus, name, type, setting) %>%
    summarise(value = mean(value))  %>%
    mutate(setting = factor(setting,
                            levels = c("Marginal", "Conditional"), ordered = TRUE)) %>%
    ggplot(aes(y = value, x = Mus, color = type, group = type, linetype = type)) +
    geom_line(size = 1) +
    xlim(c(-4, 4)) +

    facet_grid(name ~ ., scales = 'free') +
    xlab(expression(theta)) +
    ylab('') +
    theme_paper() +
    labs(col = "", linetype = "") +
    scale_color_manual(name = '', values = color_vec)
}

p_marg <- plot_summary_sim(summary_df_plot %>%
                             filter(setting == 'Marginal'))
p_cond <- plot_summary_sim(summary_df_plot %>%
                             filter(setting == 'Conditional')) +
  theme(strip.text.y = element_blank())



fig_sim <- combine_plots(p_marg, p_cond, labels = c('Marginal', 'Conditional'), nrow_plots = 2)


ggsave('simulation_summary_result.pdf', fig_sim, height = 14, width = 7)



# split positive and negative

summary_df_plot %>%
  mutate(sign = case_when(Mus <= 0 ~ 'Negative',
                          Mus >  0 ~ 'Positive')) %>%
  group_by(Mus, name, sign, type, setting) %>%
  summarise(value = mean(value))  %>%
  mutate(setting = factor(setting,
                          levels = c("Marginal", "Conditional"),
                          ordered = TRUE)) %>%
  filter(setting == 'Marginal') %>%
  ggplot(aes(y = value,
             x = Mus,
             color = type,
             group = type,
             linetype = type)) +
  geom_line(size = 1) +
  facet_grid(name ~ setting + sign, scales = 'free') +
  xlab(expression(theta)) +
  ylab('') +
  theme_paper() +
  labs(col = "", linetype = "") +
  scale_color_manual(name = '', values = color_vec)



# Figure 9 - Comparing FCR and Conditional --------------------------------
prop   <- c(1, 0.5, 0.25, 0.1, 0.05, 0.01)
ys <- seq(-8, 8, 0.01)
ys <- ys[abs(ys) > 1.96]
ct <- 1.96

result <- list()
i <- 0
for (p in prop) {
  print(p)
  i <- i + 1
  fcr_shortest <- generate_ci(ys, type = 'BY05-Adjusted standard',
                              function(mu) dp_marginal_ci(mu, r_l=1, alpha = p * alpha)) %>%
    mutate(Proportion = paste0(p * 100, '%'),
           setting    = 'Standard')

  fcr_pp       <- generate_ci(ys, type = 'BY dp+',
                              function(mu) dp_marginal_ci(mu, r_l=1.3, alpha = p * alpha)) %>%
    mutate(Proportion = paste0(p * 100, '%'),
           setting    = 'Sign Preference')


  result[[i]] <- bind_rows(fcr_pp, fcr_shortest)
}

ci_new_cond <- generate_ci(ys, type = 'Conditional dp+',
                           function(y) dp_conditional_ci(y, ct=ct, r=1.3, alpha=alpha)) %>%
  mutate(type = 'Conditional dp+',
         Proportion = 'Conditional',
         setting    = 'Sign Preference')

ci_srt_cond <- generate_ci(ys, type = 'Conditional standard',
                           function(y) shortest_conditional_ci(y, ct=ct, alpha=alpha)) %>%
  mutate(type = 'Conditional standard',
         Proportion = 'Conditional',
         setting    = 'Standard')


all_cis     <- bind_rows(result, ci_new_cond, ci_srt_cond) %>%
  mutate(Proportion = as.factor(Proportion),
         Comparison = case_when(
           y > 0 ~ "Y > 0",
           y < 0 ~ "Y < 0",
           TRUE ~ "Y = 0"
         ),
         setting = factor(setting, levels = c('Sign Preference', 'Standard')))

# Define color vector
compare_color_vec <- c(
  "BY dp+"  = "grey69",
  "BY05-Adjusted Shortest"  = "grey",
  "Conditional dp+" = "#2b83ba",
  "Conditional standard" = "#d7191c"
)

plot_cis <- all_cis %>%
  filter(y > 1.96 | y < -1.96)

unique(plot_cis$type)

ggplot(plot_cis,
       aes(x = y, col = type, linetype = Proportion)) +
  geom_line(aes(y = lower), linewidth = 1.1, alpha = 1) +
  geom_line(aes(y = upper), linewidth = 1.1, alpha = 1) +
  facet_grid(setting ~ Comparison,
             scales = 'free') +
  xlab("Y") +
  ylab(expression(theta)) +
  labs(col = "",
       linetype = "") +
  scale_color_manual(name = '',
                     values = compare_color_vec) +
  scale_linetype_manual(values = c(
    "100%" = '2f',
    "50%"  = '28',
    "25%"  = '24',
    "10%"  = '26',
    "5%"   = '22',
    "1%"   = '21',
    "Conditional" = '66'
  )) +
  theme_paper() +
  theme(legend.key.size = unit(0.5, "cm"))



ggsave('comparing_fcr_and_conditional.pdf', height = 8, width = 10)


# Figure 9b - Gradient variant of FCR vs Conditional ----------------------
prop_grad <- seq(0.01, 1, length.out = 20)
ys_grad   <- seq(-8, 8, 0.01)
ys_grad   <- ys_grad[abs(ys_grad) > 1.96]

result_grad <- list()
i <- 0
for (p in prop_grad) {
  i <- i + 1
  fcr_shortest <- generate_ci(ys_grad, type = 'BY05-Adjusted standard',
                              function(mu) dp_marginal_ci(mu, r_l=1, alpha = p * alpha)) %>%
    mutate(prop_num = p,
           setting  = 'Standard')

  fcr_pp <- generate_ci(ys_grad, type = 'BY dp+',
                        function(mu) dp_marginal_ci(mu, r_l=1.3, alpha = p * alpha)) %>%
    mutate(prop_num = p,
           setting  = 'Sign Preference')

  result_grad[[i]] <- bind_rows(fcr_pp, fcr_shortest)
}

ci_new_cond_grad <- generate_ci(ys_grad, type = 'Conditional dp+',
                                function(y) dp_conditional_ci(y, ct=ct, r=1.3, alpha=alpha)) %>%
  mutate(type = 'Conditional dp+',
         prop_num = NA,
         setting  = 'Sign Preference')

ci_srt_cond_grad <- generate_ci(ys_grad, type = 'Conditional standard',
                                function(y) shortest_conditional_ci(y, ct=ct, alpha=alpha)) %>%
  mutate(type = 'Conditional standard',
         prop_num = NA,
         setting  = 'Standard')

all_cis_grad <- bind_rows(result_grad, ci_new_cond_grad, ci_srt_cond_grad) %>%
  mutate(Comparison = case_when(
           y > 0 ~ "Y > 0",
           y < 0 ~ "Y < 0",
           TRUE  ~ "Y = 0"
         ),
         setting = factor(setting, levels = c('Sign Preference', 'Standard')),
         is_conditional = !is.na(type) & grepl("Conditional", type))

plot_cis_grad <- all_cis_grad %>%
  filter(y > 1.96 | y < -1.96)

# FCR lines: solid, alpha varies by proportion
# Conditional lines: dashed, full opacity
ggplot() +
  # FCR curves with alpha gradient
  geom_line(data = plot_cis_grad %>% filter(!is_conditional),
            aes(x = y, y = lower, group = interaction(type, prop_num),
                col = type, alpha = prop_num),
            linewidth = 0.8, linetype = "solid") +
  geom_line(data = plot_cis_grad %>% filter(!is_conditional),
            aes(x = y, y = upper, group = interaction(type, prop_num),
                col = type, alpha = prop_num),
            linewidth = 0.8, linetype = "solid") +
  # Conditional curves: dashed, full opacity
  geom_line(data = plot_cis_grad %>% filter(is_conditional),
            aes(x = y, y = lower, col = type),
            linewidth = 1.1, linetype = "dashed", alpha = 1) +
  geom_line(data = plot_cis_grad %>% filter(is_conditional),
            aes(x = y, y = upper, col = type),
            linewidth = 1.1, linetype = "dashed", alpha = 1) +
  facet_grid(setting ~ Comparison, scales = 'free') +
  xlab("Y") +
  ylab(expression(theta)) +
  labs(col = "", alpha = "Proportion") +
  scale_color_manual(name = '',
                     values = compare_color_vec) +
  scale_alpha_continuous(range = c(0.15, 1), breaks = c(0.01, 0.25, 0.5, 0.75, 1),
                         labels = scales::percent) +
  theme_paper() +
  theme(legend.key.size = unit(0.5, "cm"))

ggsave('comparing_fcr_and_conditional_gradient.pdf', height = 8, width = 10)


# Figure 11 - SURPASS HR Forest Plot --------------------------------------

ratio_endpoints <- data.frame(
  name = c("MACE-3 (Primary)", "CV Death", "MI", "Stroke",
           "All-Cause Death", "4-Point MACE", "CV Death or HF Hosp"),
  HR = c(0.92, 0.89, 0.86, 0.91, 0.84, 0.88, 0.91),
  CI_lower = c(0.83, 0.77, 0.74, 0.76, 0.75, 0.81, 0.81),
  CI_upper = c(1.01, 1.02, 1.00, 1.09, 0.94, 0.96, 1.03)
)

ratio_endpoints <- ratio_endpoints %>%
  mutate(
    log_HR = log(HR),
    SE = (log(CI_upper) - log(CI_lower)) / (2 * 1.96),
    z_stat = log_HR / SE,
    significant = abs(z_stat) > 1.96
  )

# Parameters
alpha <- 0.05
ct <- qnorm(1 - alpha / 2)
r <- 1.3
m <- nrow(ratio_endpoints)
R <- sum(ratio_endpoints$significant)
by_alpha <- (R / m) * alpha

# Compute CIs for each method
ci_results <- list()

for (i in 1:nrow(ratio_endpoints)) {
  z <- ratio_endpoints$z_stat[i]
  se <- ratio_endpoints$SE[i]
  hr <- ratio_endpoints$HR[i]
  nm <- ratio_endpoints$name[i]

  # Unadjusted
  ci_results[[length(ci_results) + 1]] <- data.frame(
    name = nm, HR = hr,
    lower = exp(log(hr) - 1.96 * se),
    upper = exp(log(hr) + 1.96 * se),
    method = 'Unadjusted'
  )

  # BY-adjusted DP-
  by_dp <- tryCatch({
    dn_marginal_ci(z, r_l = r, alpha = by_alpha)
  }, error = function(e) c(NA, NA))
  ci_results[[length(ci_results) + 1]] <- data.frame(
    name = nm, HR = hr,
    lower = exp(by_dp[1] * se),
    upper = exp(by_dp[2] * se),
    method = 'BY DP-'
  )

  # BY-adjusted MP
  by_mp <- tryCatch({
    mp_marginal_ci(-z, r = r, alpha = by_alpha)
  }, error = function(e) c(NA, NA))
  ci_results[[length(ci_results) + 1]] <- data.frame(
    name = nm, HR = hr,
    lower = exp(-by_mp[2] * se),
    upper = exp(-by_mp[1] * se),
    method = 'BY MP'
  )

  # Conditional (only for significant)
  if (ratio_endpoints$significant[i]) {
    cond_dp <- tryCatch({
      dn_conditional_ci(z, ct = ct, r = r, alpha = alpha)
    }, error = function(e) c(NA, NA))
    ci_results[[length(ci_results) + 1]] <- data.frame(
      name = nm, HR = hr,
      lower = exp(cond_dp[1] * se),
      upper = exp(cond_dp[2] * se),
      method = 'Conditional DP-'
    )

    cond_short <- tryCatch({
      shortest_conditional_ci(z, ct = ct, alpha = alpha)
    }, error = function(e) c(NA, NA))
    ci_results[[length(ci_results) + 1]] <- data.frame(
      name = nm, HR = hr,
      lower = exp(cond_short[1] * se),
      upper = exp(cond_short[2] * se),
      method = 'Conditional Unadjusted'
    )
  }
}

surpass_cis <- do.call(rbind, ci_results)

surpass_colors <- c('Unadjusted' = '#d7191c', 'BY DP-' = '#2b83ba',
                    'BY MP' = '#abdda4', 'Conditional DP-' = '#000000',
                    'Conditional Unadjusted' = '#FF7F00')

surpass_cis %>%
  filter(!is.na(lower)) %>%
  mutate(name = factor(name, levels = rev(ratio_endpoints$name))) %>%
  ggplot(aes(y = name, x = HR, color = method)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray50") +
  geom_errorbarh(aes(xmin = lower, xmax = upper),
                 height = 0.3, linewidth = 0.9,
                 position = position_dodge(width = 0.6)) +
  geom_point(size = 3, shape = 15, position = position_dodge(width = 0.6)) +
  scale_color_manual(values = surpass_colors, name = "") +
  labs(
    title = "SURPASS-CVOT: Hazard Ratio Forest Plot",
    subtitle = "Tirzepatide vs Dulaglutide | Direction-Preferring CIs (HR < 1 preferred)",
    x = "Hazard Ratio", y = "",
    caption = "Full results including difference endpoints available in supplementary table."
  ) +
  theme_paper() +
  theme(plot.caption = element_text(size = 11, hjust = 0))

ggsave('surpass_hr_forest.pdf', height = 7, width = 12)

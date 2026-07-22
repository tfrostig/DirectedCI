source('condition_ci_wfb.R')
source('conditional_ci_ns_nc.R')
source('ns_nc_marginal.R')
source('nsnc_revert_sar.R')

library(tidyverse)
library(ggpubr)
library(glue)

# Equivariant  ------------------------------------------------------------

equivariant_pp_ci <- function(y, r, alpha) {
  ci_shortest <- 2 * qnorm(1 - alpha / 2)
  if (r > 1) {
    find_beta <- function(beta) (qnorm(1 - (alpha - beta)) - qnorm(beta)) - r * ci_shortest
    beta <- uniroot(find_beta, c(alpha / 2 - 10^-9, alpha))$root
  } 
  if (r == 1) {
    beta <- alpha / 2
  }
  print(beta)
  return(y + c(qnorm(beta), qnorm(1 - (alpha - beta))))
}

generate_ci <- function(ys, type = 'none', ci_func, ...) {
  cis <- NULL 
  for (y in ys) {
    res <- tryCatch(ci_func(y, ...), error = function(e) { return(c(NA, NA))})
    cis <- rbind(cis, res)
  }
  cis <- data.frame(
    'y'     = ys, 
    'lower' = cis[,1], 
    'upper' = cis[,2], 
    'type'  = rep(type, nrow(cis))
  )
  return(cis)
}

## Comparing CIs 
ys <- seq(-6, 4, 0.01)

ci_amp <- generate_ci(ys, type = 'dp+', 
                      function(mu) ci_ns_nc(mu, r_l=1.3, r_u=1))

ci_equ <- generate_ci(ys, type = 'Equivariant', 
                      function(mu) equivariant_pp_ci(mu, r=1.3, alpha=0.05))

ci_standard <- generate_ci(ys, type = 'standard', 
                           function(mu) equivariant_pp_ci(mu, r=1, alpha=0.05))

cis_marginal <- bind_rows(ci_amp, ci_equ, ci_standard)

color_vec <- c('dp+' = '#2b83ba', 'standard' = '#d7191c', 'Equivariant' = '#cccccc')

ggplot(cis_marginal, aes(x = y, col = type, linetype = type)) +
  geom_line(aes(y = lower), linewidth = 1.1) +
  geom_line(aes(y = upper), linewidth = 1.1) +
  xlab("Y") +
  ylab(expression(theta)) +
  labs(col = "", linetype = "") +
  scale_color_manual(name = '', values = color_vec) +
  guides(linetype = 'none') +
  theme_minimal() +
  theme(
    legend.position = 'bottom', 
    legend.title = element_blank(),
    legend.key.size = unit(2, "cm")
  )

ggsave('equivariant_vs_non_equivariant.pdf', height=5, width=6)




devtools::load_all('..')
library(dplyr)
library(tidyr)
library(ggplot2)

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

full_result <- read.csv('simulation_result.csv') %>%
  pivot_longer(cols = c(mFCR, FCR, Length, WSD, SSD, min_effect))

color_vec <- c('Unadjusted' = '#d7191c', 'One-Sided' = '#000000',
               'dp+' = '#2b83ba', 'BY' = '#984EA3',
               'MP' = '#abdda4',
               'Conditional One-Sided' = 'black', 'FCR' = 'grey')

linetype_vec <- c('Conditional' = 'solid',
                 'BY Adjusted' = 'twodash')

# Descriptive pi_1 labels
pi1_labels <- c('0.05' = expression(pi[1] ~ "= 0.05 (5% non-null)"),
                '0.5'  = expression(pi[1] ~ "= 0.5 (50% non-null)"))
pi1_labeller <- labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                   '0.5'  = 'pi_1 = 0.5 (50% non-null)'))


##
full_result %>%
  mutate(name = case_when(name == 'SSD' ~ 'Sign \n Determination \n (Excluding 0)',
                          name == 'WSD' ~ 'Sign \n Determination \n (Including 0)',
                          TRUE ~ name)) %>%
  filter(rho == -0.7, name %in% c('FCR', 'mFCR'), ct < 2) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point() +
  geom_line() +
  geom_hline(yintercept = 0.05, color = "grey") +
  facet_grid(name ~ pi_1, scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  labs(
    x = expression(theta)
  )


ggsave('fcr_cond_compare_error.pdf', height=4, width=6)




### Results mFCR and FCR
##

##
full_result %>%
  filter(name %in% c('WSD', 'SSD')) %>%
  mutate(name = case_when(name == 'SSD' ~ 'Sign \n Determination \n (Excluding 0)',
                          name == 'WSD' ~ 'Sign \n Determination \n (Including 0)',
                          TRUE ~ name)) %>%
  filter(rho == -0.7, ct < 2) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point() +
  geom_line(linewidth=1.05) +
  facet_grid(name ~ pi_1, scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  scale_linetype_manual(name = '', values = linetype_vec) +
  labs(
    x = expression(theta)
  ) +
  guides(linetype = guide_legend(title = NULL))




ggsave('fcr_cond_compare_power.pdf', height=4, width=6)



### Power simulation

full_result %>%
  filter(name %in% c('Length', 'min_effect'), ct < 2, rho == 0.7) %>%
  mutate(name = case_when(name == 'min_effect' ~ 'Minimal Effect Size',
                          TRUE ~ name)) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point() +
  geom_line() +
  facet_grid(name ~ pi_1, scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  scale_linetype_manual(values = linetype_vec) +
  labs(
    x = expression(theta)
  )



ggsave('fcr_cond_compare_len_min_effect.pdf', height=4, width=6)


### Power simulation

full_result %>%
  filter(name %in% c('mFCR', 'Length', 'min_effect'), ct < 2, rho == 0.7) %>%
  mutate(name = case_when(name == 'min_effect' ~ 'Minimal Effect Size',
                          TRUE ~ name)) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point() +
  geom_line() +
  facet_grid(name + setting ~ pi_1, scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  labs(
    x = expression(theta)
  )



ggsave('fcr_cond_compare_combined.pdf', height=8, width=6)



shape_vec <- c('MP' = 17, 'dp+' = 25, 'Unadjusted' = 20)


full_result %>%
  filter(name %in% c('Length', 'mFCR', 'min_effect', "WSD"), rho == 0.7, pi_1 %in% c(0.05, 0.5), p == 20) %>%
  mutate(name = case_when(name == 'min_effect' ~ 'Minimal Effect Size',
                          name == "WSD" ~ "Proportion of \n Sign Determination",
                          TRUE ~ name),
         all_name = paste(setting, type)) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point(aes(shape = type)) +
  geom_line() +
  facet_grid(name ~ pi_1 , scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  scale_shape_manual(name = '', values = shape_vec) +
  guides(color = guide_legend(override.aes = list(shape = c(17, 25, 20)))) +
  labs(
    x = expression(theta)
  )



ggsave('fcr_cond_compare_combined.pdf', height=10, width=10)



## Full Results For appendix



full_result %>%
  filter(name %in% c('FCR', 'mFCR', 'Length', 'min_effect', "WSD"), rho == 0.7, p == 20) %>%
  mutate(name = case_when(name == 'min_effect' ~ 'Minimal Effect Size',
                          name == "WSD" ~ "Proportion of \n Sign Determination",
                          TRUE ~ name),
         all_name = paste(setting, type)) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point(aes(shape = type)) +
  geom_line() +
  facet_grid(name ~ pi_1 , scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  scale_shape_manual(name = '', values = shape_vec) +
  guides(color = guide_legend(override.aes = list(shape = c(17, 25, 20)))) +

  labs(
    x = expression(theta)
  )



ggsave('fcr_cond_compare_combined_appendix_m20.pdf', height=8, width=8)





full_result %>%
  filter(name %in% c('FCR', 'mFCR', 'Length', 'min_effect', "WSD"), rho == 0.7, p == 50) %>%
  mutate(name = case_when(name == 'min_effect' ~ 'Minimal Effect Size',
                          name == "WSD" ~ "Proportion of \n Sign Determination",
                          TRUE ~ name),
         all_name = paste(setting, type)) %>%
  ggplot(aes(y = value, x = snr, color = type, linetype = setting)) +
  geom_point(aes(shape = type)) +
  geom_line() +
  facet_grid(name ~ pi_1 , scale = 'free',
             labeller = labeller(pi_1 = c('0.05' = 'pi_1 = 0.05 (5% non-null)',
                                           '0.5'  = 'pi_1 = 0.5 (50% non-null)'))) +
  theme_paper() +
  theme(
    axis.title.x = element_text(size = 22),
    axis.title.y = element_blank()
  ) +
  scale_color_manual(name = '', values = color_vec) +
  scale_shape_manual(name = '', values = shape_vec) +
  guides(color = guide_legend(override.aes = list(shape = c(17, 25, 20)))) +

  labs(
    x = expression(theta)
  )



ggsave('fcr_cond_compare_combined_appendix_m50.pdf', height=8, width=8)

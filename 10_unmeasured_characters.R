# Capturing unmeasured characters

# Methods
  # simulate phylogeny
  # simulate x continuous traits
  # simulate y categorical, homologous traits
  # sample 1:x, 1:y traits and calculate correlations between time, trait, and function

  source("R/simulate_correlations.R")
  source("R/simulate_correlation_gradient.R")




  output <- simulate_correlation_gradient(max_measured = 20,
                        n_trees = 10,
                        n_tips = 1000,
                        n_years = 100,
                        seed = 2005,
                        sigma_vector = c(0,.00001, .0001, .001, .01, .1, 1, 10))


# correlation should change as a function of measured and unmeasured characters considered

library(ggplot2)
library(colorspace)

out_cor %>%
  filter(var1 == "fd_sampled",
         var2 %in% c("mpd_time","mpd_trait"))%>%
  pivot_wider(names_from = var2)%>%
  mutate(delta_mpd = mpd_trait-mpd_time)%>%
  group_by(n_traits_measured,sigma) %>%
  summarize(delta_mpd = mean(delta_mpd)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = sigma,
                       color = delta_mpd))+
  geom_point()+
  scale_color_viridis_c()

out_cor %>%
  filter(var1 == "fu_sampled",
         var2 %in% c("ed_time","ed_trait"))%>%
  pivot_wider(names_from = var2)%>%
  mutate(delta_ed = ed_trait-ed_time)%>%
  group_by(n_traits_measured,sigma) %>%
  summarize(delta_ed = mean(delta_ed)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = sigma,
                       color = delta_ed))+
  geom_point()+
  scale_color_viridis_c()+
  scale_y_log10()


unique(out_cor$var1)


# Show how correlation with "true" fd is with functional-phylo metric at lower sampling

out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_trait")) %>%
  pivot_wider(names_from = var2) %>%
  mutate(delta_corr = ed_trait-fu_sampled)%>%
  group_by(n_traits_measured,sigma) %>%
  summarize(delta_corr = mean(delta_corr)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = sigma,
                       color = delta_corr))+
  geom_point()+
  scale_color_continuous_diverging()+
  #scale_color_viridis_c()+
  scale_y_log10()



out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time")) %>%
  pivot_wider(names_from = var2) %>%
  mutate(delta_corr = ed_time-fu_sampled)%>%
  group_by(n_traits_measured,sigma) %>%
  summarize(delta_corr = mean(delta_corr)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = sigma,
                       color = delta_corr))+
  geom_point()+
  scale_color_continuous_diverging()+
  #scale_color_viridis_c()+
  scale_y_log10()


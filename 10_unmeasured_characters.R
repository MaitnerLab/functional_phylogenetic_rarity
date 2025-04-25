# Capturing unmeasured characters

# Methods
  # simulate phylogeny
  # simulate x continuous traits
  # simulate y categorical, homologous traits
  # sample 1:x, 1:y traits and calculate correlations between time, trait, and function

  source("R/simulate_correlations.R")

  output <- simulate_correlations(max_measured = 10,
                        max_unmeasured = 20,
                        n_trees = 10,
                        n_tips = 1000,
                        n_years = 100,
                        seed = 2005)


# correlation should change as a function of measured and unmeasured characters considered

library(ggplot2)

output %>%
  filter(var1=="fu_sampled_plus_cat",
         var2=="ed_trait") %>%
  #filter(n_traits_measured == 10)%>%
  group_by(n_traits_measured,n_traits_unmeasured) %>%
  summarize(mean_cor = mean(value)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = n_traits_unmeasured,
                       color = mean_cor,
                       fill=mean_cor))+
  geom_point()+
  scale_color_viridis_c()



output %>%
  filter(var1=="fu_sampled_plus_cat",
         var2=="ed_trait") %>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()

output %>%
  filter(var1=="fu_sampled_plus_cat",
         var2=="ed_time") %>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()


# Maybe I want to look at the IMPROVEMENT in time vs trait


output$correlations %>%
  filter(var1 == "fu_sampled_plus_cat",
         var2 %in% c("ed_time","ed_trait"))%>%
  pivot_wider(names_from = var2)%>%
  mutate(delta_ed = ed_trait-ed_time)%>%
  group_by(n_traits_measured,n_traits_unmeasured) %>%
  summarize(delta_ed = mean(delta_ed)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = n_traits_unmeasured,
                       color = delta_ed))+
  geom_point()+
  scale_color_viridis_c()



output$correlations %>%
  filter(var1 == "fd_sampled_plus_cat",
         var2 %in% c("mpd_time","mpd_trait"))%>%
  pivot_wider(names_from = var2)%>%
  mutate(delta_mpd = mpd_trait-mpd_time)%>%
  group_by(n_traits_measured,n_traits_unmeasured) %>%
  summarize(delta_mpd = mean(delta_mpd)) %>%
  ggplot(mapping = aes(x = n_traits_measured,
                       y = n_traits_unmeasured,
                       color = delta_mpd))+
  geom_point()+
  scale_color_viridis_c()


unique(output$var1)

output$correlations %>%
  filter(var1=="fd_sampled_plus_cat",
         var2=="mpd_time") %>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()

output$correlations %>%
  filter(var1=="fd_sampled_plus_cat",
         var2=="mpd_trait") %>%
  group_by(var1,var2)%>%
  mutate(value=scale(value))%>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()



output$correlations %>%
  filter(var1=="fd_sampled_plus_cat",
         var2=="mpd_time") %>%
  group_by(var1,var2)%>%
  mutate(value=scale(value))%>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()



output$correlations %>%
  filter(var1=="fd_all",
         var2=="mpd_time") %>%
  group_by(var1,var2)%>%
  mutate(value=scale(value))%>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()

output$correlations %>%
  filter(var1=="fd_all",
         var2=="mpd_trait") %>%
  group_by(var1,var2)%>%
  mutate(value=scale(value))%>%
  lm(data = .,value ~ n_traits_measured + n_traits_unmeasured + n_traits_measured*n_traits_unmeasured)%>%
  summary()


cor(output$raw)

unique(output$correlations$var1)

output$raw %>%
  select(fd_all,mpd_time,n_traits_measured)%>%
  group_by(n_traits_measured)%>%
  summarise(cor = cor(fd_all,mpd_time))

output$raw %>%
  select(fd_all,mpd_trait,n_traits_measured)%>%
  group_by(n_traits_measured)%>%
  summarise(cor = cor(fd_all,mpd_trait))


output$raw %>%
  select(fu_all,ed_time,n_traits_measured) %>%
  group_by(n_traits_measured) %>%
  summarise(cor = cor(fu_all,ed_time))


output$raw %>%
  select(fu_all,ed_trait,n_traits_measured)%>%
  group_by(n_traits_measured)%>%
  summarise(cor = cor(fu_all,ed_trait))






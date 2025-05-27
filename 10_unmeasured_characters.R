# Capturing unmeasured characters

# Methods
  # simulate phylogeny
  # simulate x continuous traits
  # simulate y categorical, homologous traits
  # sample 1:x, 1:y traits and calculate correlations between time, trait, and function

  source("R/simulate_correlations.R")
  source("R/simulate_correlation_gradient.R")


  #

  #note: assumed root sigma is 0.1

  root_sigma <- 0.1

  # 0.1k

  if(!file.exists("simulation_outputs/n_traits_output_.1k.RDS")){

    n_traits_output_.1k <- simulate_correlation_gradient(max_measured = 20,
                                                         n_trees = 20,
                                                         n_tips = 100,
                                                         n_years = 100,
                                                         seed = 2005,
                                                         sigma_vector = c(0, .001, .005, .01, .1, 1))

    saveRDS(n_traits_output_.1k,file = "simulation_outputs/n_traits_output_.1k.RDS")

  }else{

    n_traits_output_.1k <- readRDS("simulation_outputs/n_traits_output_.1k.RDS")

  }


  # 1k

  if(!file.exists("simulation_outputs/n_traits_output_1k.RDS")){

    n_traits_output_1k <- simulate_correlation_gradient(max_measured = 20,
                                                        n_trees = 20,
                                                        n_tips = 100,
                                                        n_years = 1000,
                                                        seed = 2005,
                                                        sigma_vector = c(0, .001, .005, .01, .1, 1))

    saveRDS(n_traits_output_1k,file = "simulation_outputs/n_traits_output_1k.RDS")

  }else{

    n_traits_output_1k <- readRDS("simulation_outputs/n_traits_output_1k.RDS")

  }

  # 100k

  if(!file.exists("simulation_outputs/n_traits_output_100k.RDS")){

    n_traits_output_100k <- simulate_correlation_gradient(max_measured = 20,
                                                          n_trees = 20,
                                                          n_tips = 100,
                                                          n_years = 100000,
                                                          seed = 2005,
                                                          sigma_vector = c(0, .001, .005, .01, .1, 1))

    saveRDS(n_traits_output_100k,file = "simulation_outputs/n_traits_output_100k.RDS")

  }else{

    n_traits_output_100k <- readRDS("simulation_outputs/n_traits_output_100k.RDS")

  }




# correlation should change as a function of measured characters considered

library(ggplot2)
library(colorspace)

  # sigma_prime_labeller <- function(variable, value) {
  #   sapply(value, function(x) bquote(sigma*"\u2032" == .(x)))
  # }

# FU

  n_traits_output_.1k$out_cor %>%
    filter(var1 == "fu_all",
           var2 %in% c("fu_sampled","ed_time","ed_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                            var2 == "ed_time" ~ "ED(time)",
                            var2 == "ed_trait" ~ "ED(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Uniq.","ED(trait)","ED(time)"))%>%
    mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
    #               width = 1)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Uniqueness")+
    scale_color_manual(values = c("Func.Uniq."="hotpink",
                                  "ED(trait)"= "skyblue",
                                  "ED(time)" = "purple"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())


  n_traits_output_1k$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","ED(trait)","ED(time)"))%>%
  mutate(relative_sigma = (sigma^2*n_traits_output_1k$sampling_md$n_years)/root_sigma) %>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "ED(trait)"= "skyblue",
                                "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())

  n_traits_output_100k$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","ED(trait)","ED(time)"))%>%
  mutate(relative_sigma = (sigma^2*n_traits_output_100k$sampling_md$n_years)/root_sigma) %>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "ED(trait)"= "skyblue",
                                "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


#FD

  n_traits_output_1k$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100) %>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "skyblue",
                                "MPD(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())



#######################################

  n_traits_output_1k$out_cor %>%
  filter(var1 == "fu_sampled",
         var2 %in% c("ed_time","ed_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "ED(trait)","ED(time)"))%>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Sampled Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "ED(trait)"= "skyblue",
                                "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


  n_traits_output_1k$out_cor %>%
  filter(var1 == "fd_sampled",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Sampled Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "skyblue",
                                "MPD(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())

########################################

source("R/simulate_correlation_gradient_phy_scale.R")


  if(!file.exists("simulation_outputs/phy_scale_output.RDS")){

    phy_scale_output <- simulate_correlation_gradient_phy_scale(n_traits_measured = 20,
                                                                n_trees = 20,
                                                                n_tips = 100,
                                                                n_years = 1000,
                                                                seed = 2005,
                                                                #sigma_vector = c(0, .0001, .001, .01, .1)
                                                                sigma_vector = c(0, .001, .005, .01, .1, 1))

    saveRDS(phy_scale_output,file = "simulation_outputs/phy_scale_output.RDS")

  }else{

    phy_scale_output <- readRDS("simulation_outputs/phy_scale_output.RDS")

  }

phy_scale_output$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_spp_measured = clade_size/max(clade_size)*100)%>%
  mutate(var2 = case_when(var2 == "fd_all" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  group_by(pct_spp_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_spp_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Clade Size (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "skyblue",
                                "MPD(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


phy_scale_output$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("ed_time","ed_trait")) %>%
  mutate(pct_spp_measured = clade_size/max(clade_size)*100)%>%
  mutate(var2 = case_when(var2 == "fu_all" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "ED(trait)","ED(time)"))%>%
  group_by(pct_spp_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_spp_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Clade Size (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "ED(trait)"= "skyblue",
                                "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


#clade age


phy_scale_output$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_time_measured = clade_crown_age/max(clade_crown_age)*100)%>%
  mutate(var2 = case_when(var2 == "fd_all" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  group_by(pct_time_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_time_measured,
                       y = mean_value,
                       color = var2))+
  geom_point(alpha=0.5)+
  geom_smooth(method = "lm",
              se = FALSE,linewidth = 2)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Clade Age (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "skyblue",
                                "MPD(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


phy_scale_output$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("ed_time","ed_trait")) %>%
  mutate(pct_time_measured = clade_crown_age/max(clade_crown_age)*100)%>%
  mutate(var2 = case_when(var2 == "fu_all" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "ED(trait)","ED(time)"))%>%
  group_by(pct_time_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_time_measured,
                       y = mean_value,
                       color = var2))+
  geom_point(alpha=0.5)+
  geom_smooth(method = "lm",
              se = FALSE,
              alpha = 1,
              mapping = aes(fill=var2),
              linewidth = 2)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Clade Age (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "ED(trait)"= "skyblue",
                                "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


################################################################

  # Simulate sampling trait observation density (eg. sampling among trait x species, not just by traits)

source("R/simulate_correlation_gradient_sampling_density.R")


if(!file.exists("simulation_outputs/sampling_density_output.RDS")){

  sampling_density_output <-
    simulate_correlation_gradient_sampling_density(n_traits_total = 20,
                                                   n_trees = 20,
                                                   n_tips = 100,
                                                   n_years = 1000,
                                                   seed = 2005,
                                                   sigma_vector = c(0, .001, .005, .01, .1, 1),
                                                   coverage_vector = seq(from = 10,to=100,by=10), #remember, this is in PERCENT
                                                   max_attempts = 10)

  saveRDS(sampling_density_output,
          file = "simulation_outputs/sampling_density_output.RDS")

}else{

  phy_scale_output <- readRDS("simulation_outputs/phy_scale_output.RDS")

}


sampling_density_output$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("ed_time","ed_trait")) %>%
  mutate(pct_coverage = trait_coverage_pct)%>%
  mutate(var2 = case_when(var2 == "fu_all" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "ED(trait)","ED(time)"))%>%
  mutate(Relative_Sigma = (sigma*1000)/0.1)%>%
  group_by(pct_coverage,Relative_Sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_coverage,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~Relative_Sigma,nrow=1)+
  xlab("Overall Trait Coverage (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "ED(trait)"= "skyblue",
                                "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


sampling_density_output$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_coverage = trait_coverage_pct)%>%
  mutate(var2 = case_when(var2 == "fu_all" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  mutate(Relative_Sigma = (sigma*1000)/0.1)%>%
  group_by(pct_coverage,Relative_Sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_coverage,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(method = "loess",
              se = FALSE)+
  # geom_errorbar(mapping = aes(ymin = mean_value-sd_value,ymax=mean_value+sd_value),
  #               width = 1)+
  facet_wrap(~Relative_Sigma,nrow=1)+
  xlab("Overall Trait Coverage (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "skyblue",
                                "MPD(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())

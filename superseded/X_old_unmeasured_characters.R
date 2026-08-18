# Capturing unmeasured characters

# Methods
  # simulate phylogeny
  # simulate x continuous traits
  # simulate y categorical, homologous traits
  # sample 1:x, 1:y traits and calculate correlations between time, trait, and function

  library(tidyverse)
  library(ggplot2)
  library(colorspace)
  library(ggpubr)


##############################################
  source("superseded/simulate_correlations.R")
  source("superseded/simulate_correlation_gradient.R")


  #

  #note: assumed root sigma is 0.1

  root_sigma <- 0.1

  # 0.1k

  if(!file.exists("simulation_outputs/n_traits_output_.1k.RDS")){

    n_traits_output_.1k <- simulate_correlation_gradient(max_measured = 10,
                                                         n_trees = 100,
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

    n_traits_output_1k <- simulate_correlation_gradient(max_measured = 10,
                                                        n_trees = 100,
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

    n_traits_output_100k <- simulate_correlation_gradient(max_measured = 10,
                                                          n_trees = 100,
                                                          n_tips = 100,
                                                          n_years = 100000,
                                                          seed = 2005,
                                                          sigma_vector = c(0, .001, .005, .01, .1, 1))

    saveRDS(n_traits_output_100k,file = "simulation_outputs/n_traits_output_100k.RDS")

  }else{

    n_traits_output_100k <- readRDS("simulation_outputs/n_traits_output_100k.RDS")

  }


#######################################################

  # Sim 1


# Number of replicates

  n_traits_output_1k$out_cor%>%
    filter(var1=="fu_all",var2=="fu_all")%>%
    nrow() #6000, as expected


# FU/FD and time


  t100_plot <-
  n_traits_output_.1k$out_cor %>%
    filter(sigma <= 0.005)%>%
    filter(var1 == "fu_all",
           var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                            var2 == "ed_time" ~ "ED(time)",
                            var2 == "ed_trait" ~ "ED(trait)",
                            var2 == "nnd_time" ~ "NND(time)",
                            var2 == "nnd_trait" ~ "NND(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
    #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Uniqueness")+
    scale_color_manual(values = c("Func.Uniq."="hotpink",
                                  "NND(trait)"="deepskyblue3",
                                  "ED(trait)"= "skyblue",
                                  "NND(time)" ="darkmagenta",
                                  "ED(time)" = "purple"))+
    scale_fill_manual(values = c("Func.Uniq."="hotpink",
                                 "NND(trait)"= "deepskyblue3",
                                 "ED(trait)"= "skyblue",
                                 "NND(time)" ="darkmagenta",
                                 "ED(time)" = "purple"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())+
    ggtitle("Time = 100")


  t1000_plot <-
  n_traits_output_1k$out_cor %>%
    filter(sigma <= 0.005)%>%
    filter(var1 == "fu_all",
           var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                            var2 == "ed_time" ~ "ED(time)",
                            var2 == "ed_trait" ~ "ED(trait)",
                            var2 == "nnd_time" ~ "NND(time)",
                            var2 == "nnd_trait" ~ "NND(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
    #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Uniqueness")+
    scale_color_manual(values = c("Func.Uniq."="hotpink",
                                  "NND(trait)"="deepskyblue3",
                                  "ED(trait)"= "skyblue",
                                  "NND(time)" ="darkmagenta",
                                  "ED(time)" = "purple"))+
    scale_fill_manual(values = c("Func.Uniq."="hotpink",
                                 "NND(trait)"= "deepskyblue3",
                                 "ED(trait)"= "skyblue",
                                 "NND(time)" ="darkmagenta",
                                 "ED(time)" = "purple"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())+
    ggtitle("Time = 1,000")


  t100000_plot <-
  n_traits_output_100k$out_cor %>%
    filter(sigma <= 0.005)%>%
    filter(var1 == "fu_all",
           var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                            var2 == "ed_time" ~ "ED(time)",
                            var2 == "ed_trait" ~ "ED(trait)",
                            var2 == "nnd_time" ~ "NND(time)",
                            var2 == "nnd_trait" ~ "NND(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
    #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Uniqueness")+
    scale_color_manual(values = c("Func.Uniq."="hotpink",
                                  "NND(trait)"="deepskyblue3",
                                  "ED(trait)"= "skyblue",
                                  "NND(time)" ="darkmagenta",
                                  "ED(time)" = "purple"))+
    scale_fill_manual(values = c("Func.Uniq."="hotpink",
                                 "NND(trait)"= "deepskyblue3",
                                 "ED(trait)"= "skyblue",
                                 "NND(time)" ="darkmagenta",
                                 "ED(time)" = "purple"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())+
    ggtitle("Time = 100,000")


  # FD and time

  t100_fd_plot <-
    n_traits_output_.1k$out_cor %>%
    filter(sigma <= 0.005)%>%
    filter(var1 == "fd_all",
           var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                            var2 == "mpd_time" ~ "MPD(time)",
                            var2 == "mpd_trait" ~ "MPD(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
    mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Distinctiveness")+
    scale_color_manual(values = c("Func.Dist."="hotpink",
                                  "MPD(trait)"= "deepskyblue3",
                                  "MPD(time)" = "darkmagenta"))+
    scale_fill_manual(values = c("Func.Dist."="hotpink",
                                 "MPD(trait)"= "deepskyblue3",
                                 "MPD(time)" = "darkmagenta"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())+
    ggtitle("Time = 100")

  t1000_fd_plot <-
    n_traits_output_1k$out_cor %>%
    filter(sigma <= 0.005)%>%
    filter(var1 == "fd_all",
           var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                            var2 == "mpd_time" ~ "MPD(time)",
                            var2 == "mpd_trait" ~ "MPD(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
    mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Distinctiveness")+
    scale_color_manual(values = c("Func.Dist."="hotpink",
                                  "MPD(trait)"= "deepskyblue3",
                                  "MPD(time)" = "darkmagenta"))+
    scale_fill_manual(values = c("Func.Dist."="hotpink",
                                 "MPD(trait)"= "deepskyblue3",
                                 "MPD(time)" = "darkmagenta"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())+
    ggtitle("Time = 1,000")


  t100000_fd_plot <-
    n_traits_output_100k$out_cor %>%
    filter(sigma <= 0.005)%>%
    filter(var1 == "fd_all",
           var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                            var2 == "mpd_time" ~ "MPD(time)",
                            var2 == "mpd_trait" ~ "MPD(trait)"))%>%
    mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
    mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Distinctiveness")+
    scale_color_manual(values = c("Func.Dist."="hotpink",
                                  "MPD(trait)"= "deepskyblue3",
                                  "MPD(time)" = "darkmagenta"))+
    scale_fill_manual(values = c("Func.Dist."="hotpink",
                                 "MPD(trait)"= "deepskyblue3",
                                 "MPD(time)" = "darkmagenta"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())+
    ggtitle("Time = 100,000")


  time_fu_plot <- ggarrange(t100_plot,t1000_plot,t100000_plot,
            ncol = 1,
            common.legend = TRUE,
            legend = "bottom",
            labels = c("A","C","E"))

  time_fd_plot <- ggarrange(t100_fd_plot,t1000_fd_plot,t100000_fd_plot,
            ncol = 1,
            common.legend = TRUE,
            legend = "bottom",
            labels = c("B","D","F"))


combined_time_plot <- ggarrange(time_fu_plot,time_fd_plot,ncol = 2)

ggsave(filename = "figures/combined_time_plot.jpg",
       plot = combined_time_plot,
       height = 12,
       width = 12,
       units = "in",
       dpi = 300)

ggsave(filename = "figures/combined_time_plot.svg",
       plot = combined_time_plot,
       height = 12,
       width = 12,
       units = "in",
       dpi = 300)



test <- data.frame(n_traits_output_100k$out_cor,
           time=100000)%>%
  bind_rows(data.frame(n_traits_output_.1k$out_cor,
                       time=100))%>%
  bind_rows(data.frame(n_traits_output_1k$out_cor,
                       time=1000))%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait"))


  # Note that this model isn't good enough to report, just a quick and dirty for my personal edification
    # if we want to include this, will need to modify it to include a term for the curvature and use a distribution bounded on -1,1
  lm(value ~ var2+n_traits_measured+sigma+time+
        var2*n_traits_measured+
        var2*sigma+
        var2*time
      ,data = test)%>%
    summary()



############################

# Sim 1

  #Sampled/ total FD/FU

  total_fd_plot <-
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
    #filter(pct_traits_measured < 30)%>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
    scale_fill_manual(values = c("Func.Dist."="hotpink",
                                  "MPD(trait)"= "deepskyblue3",
                                  "MPD(time)" = "darkmagenta"))+

  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


  total_fu_plot <-
    n_traits_output_1k$out_cor %>%
    filter(var1 == "fu_all",
           var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
    mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                            var2 == "ed_time" ~ "ED(time)",
                            var2 == "ed_trait" ~ "ED(trait)",
                            var2 == "nnd_time" ~ "NND(time)",
                            var2 == "nnd_trait" ~ "NND(trait)"))%>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100) %>%
    mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
    group_by(pct_traits_measured,sigma,var2) %>%
    summarize(mean_value = mean(value),
              sd_value = sd(value)) %>%
    ggplot(mapping = aes(x = pct_traits_measured,
                         y = mean_value,
                         color = var2))+
    geom_point()+
    geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
    xlab("Traits Measured (%)")+
    ylab("Correlation with Total Functional Uniqueness")+
    scale_color_manual(values = c("Func.Uniq."="hotpink",
                                  "NND(trait)"="deepskyblue3",
                                  "ED(trait)"= "skyblue",
                                  "NND(time)" ="darkmagenta",
                                  "ED(time)" = "purple"))+
    scale_fill_manual(values = c("Func.Uniq."="hotpink",
                                 "NND(trait)"= "deepskyblue3",
                                 "ED(trait)"= "skyblue",
                                 "NND(time)" ="darkmagenta",
                                 "ED(time)" = "purple"))+
    theme_bw()+
    scale_x_continuous(expand = c(0,0))+
    scale_y_continuous(expand = c(0,0))+
    theme(legend.title = element_blank())


  sampled_fu_plot <-
  n_traits_output_1k$out_cor %>%
    filter(var1 == "fu_all",
           var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
    mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                            var2 == "ed_time" ~ "ED(time)",
                            var2 == "ed_trait" ~ "ED(trait)",
                            var2 == "nnd_time" ~ "NND(time)",
                            var2 == "nnd_trait" ~ "NND(trait)"))%>%
    mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
    mutate(var2 = fct_relevel(var2, "ED(trait)","ED(time)"))%>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Sampled Functional Uniqueness")+
    scale_color_manual(values = c("Func.Uniq."="hotpink",
                                  "NND(trait)"="deepskyblue3",
                                  "ED(trait)"= "skyblue",
                                  "NND(time)" ="darkmagenta",
                                  "ED(time)" = "purple"))+
    scale_fill_manual(values = c("Func.Uniq."="hotpink",
                                 "NND(trait)"= "deepskyblue3",
                                 "ED(trait)"= "skyblue",
                                 "NND(time)" ="darkmagenta",
                                 "ED(time)" = "purple"))+
    theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


  sampled_fd_plot <-
  n_traits_output_1k$out_cor %>%
  filter(var1 == "fd_sampled",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
    geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                              ymax=mean_value+sd_value,
                              fill=var2),
                alpha = 0.3,
                color=NA)+
    facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Sampled Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
    scale_fill_manual(values = c("Func.Dist."="hotpink",
                                  "MPD(trait)"= "deepskyblue3",
                                  "MPD(time)" = "darkmagenta"))+

  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


  sim1_fu_plot <- ggarrange(total_fu_plot,
            sampled_fu_plot,
            ncol = 1,
            common.legend = TRUE,
            legend = "bottom",
            labels = c("A","C"))

  sim1_fd_plot <- ggarrange(total_fd_plot,
            sampled_fd_plot,
            ncol = 1,
            common.legend = TRUE,
            legend = "bottom",
            labels = c("B","D"))

  combined_sim1_plot <- ggarrange(sim1_fu_plot,sim1_fd_plot,ncol = 2)

  ggsave(filename = "figures/combined_sim1_plot.jpg",
         plot = combined_sim1_plot,
         height = 12,
         width = 12,
         units = "in",
         dpi = 300)

  ggsave(filename = "figures/combined_sim1_plot.svg",
         plot = combined_sim1_plot,
         height = 12,
         width = 12,
         units = "in",
         dpi = 300)



########################################


  # Simulate sampling trait observation density (e.g., sampling among trait x species, not just by traits)

  # Sim 2


source("superseded/simulate_correlation_gradient_sampling_density.R")


if(!file.exists("simulation_outputs/sampling_density_output.RDS")){

  sampling_density_output <-
    simulate_correlation_gradient_sampling_density(n_traits_total = 10,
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

  sampling_density_output <- readRDS("simulation_outputs/sampling_density_output.RDS")

}

sampling_density_fu_plot <-
sampling_density_output$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  mutate(pct_coverage = trait_coverage_pct)%>%
  #mutate(Relative_Sigma = (sigma*1000)/0.1)%>%
  group_by(pct_coverage,sigma,var2) %>%
  summarize(mean_value = mean(value,na.rm=TRUE),
            sd_value = sd(value,na.rm=TRUE)) %>%
  ggplot(mapping = aes(x = pct_coverage,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  # geom_smooth(method = "lm",
  #             se = FALSE)+
  geom_smooth(method = "loess",
              se = FALSE)+
  # geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
  #                           ymax=mean_value+sd_value,
  #                           fill=var2),
  #             alpha = 0.3,
  #             color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Overall Trait Completeness (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq." = "hotpink",
                                "NND(trait)" = "deepskyblue3",
                                "ED(trait)" = "skyblue",
                                "NND(time)" = "darkmagenta",
                                "ED(time)"= "purple"))+
  scale_fill_manual(values = c("Func.Uniq." = "hotpink",
                               "NND(trait)" = "deepskyblue3",
                               "ED(trait)" = "skyblue",
                               "NND(time)" = "darkmagenta",
                               "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


sampling_density_fd_plot <-
sampling_density_output$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled",
           "mpd_time","mpd_trait")) %>%
  mutate(pct_coverage = trait_coverage_pct)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  #mutate(Relative_Sigma = (sigma*1000)/0.1)%>%
  group_by(pct_coverage,sigma,var2) %>%
  summarize(mean_value = mean(value,na.rm=TRUE),
            sd_value = sd(value,na.rm=TRUE)) %>%
  ggplot(mapping = aes(x = pct_coverage,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(method = "loess",
              se = FALSE)+
  # geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
  #                           ymax=mean_value+sd_value,
  #                           fill=var2),
  #             alpha = 0.3,
  #             color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  #xlab("Overall Trait Coverage (%)")+
  xlab("Overall Trait Completeness (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_fill_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+

  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


combined_sampling_density_plot <- ggarrange(sampling_density_fu_plot,
                                     sampling_density_fd_plot,
                                     ncol = 2,
                                     common.legend = FALSE,
                                     legend = "bottom",
                                     labels = c("A","B"))


ggsave(filename = "figures/combined_sampling_density_plot.jpg",
       plot = combined_sampling_density_plot,
       height = 6,
       width = 12,
       units = "in",
       dpi = 300)

ggsave(filename = "figures/combined_sampling_density_plot.svg",
       plot = combined_sampling_density_plot,
       height = 6,
       width = 12,
       units = "in",
       dpi = 300)


##############################################

# Sim 3

source("superseded/simulate_correlation_gradient_phy_scale.R")


if(!file.exists("simulation_outputs/phy_scale_output.RDS")){

  phy_scale_output <- simulate_correlation_gradient_phy_scale(n_traits_measured = 10,
                                                              n_trees = 100,
                                                              n_tips = 100,
                                                              n_years = 1000,
                                                              seed = 2005,
                                                              #sigma_vector = c(0, .0001, .001, .01, .1)
                                                              sigma_vector = c(0, .001, .005, .01, .1, 1))

  saveRDS(phy_scale_output,file = "simulation_outputs/phy_scale_output.RDS")

}else{

  phy_scale_output <- readRDS("simulation_outputs/phy_scale_output.RDS")

}

  # How many data points?

  # Clades?

  phy_scale_output$out_cor %>% #corr output is one row per clade, per tree, per sigma prime
  filter(var1== "fu_all",var2=="fu_all")%>%
    na.omit()%>%
    nrow()


  # 10308/(6*100) = 17.18 clades per tree


  # Species-level?

  phy_scale_output$out_raw %>% #raw output is one row per species per clade per tree per sigma prime
    group_by(sigma,tree)%>%
    tally()%>%
    ungroup()%>%
    summarise(mean_n = mean(n)) #532 species across all clades

    #532/17.2 = an average of 30.93 species per clade


phy_scale_fd_plot <-
phy_scale_output$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_spp_measured = clade_size/max(clade_size)*100)%>%
  mutate(var2 = case_when(var2 == "fd_all" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  mutate(pct_spp_measured = round(pct_spp_measured))%>%
  group_by(pct_spp_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_spp_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(method = "lm",
              se = FALSE)+
  # geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
  #                           ymax=mean_value+sd_value,
  #                           fill=var2),
  #             alpha = 0.3,
  #             color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Clade Size (%)")+
  ylab("Correlation with Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())

phy_scale_fu_plot <-
phy_scale_output$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_spp_measured = clade_size/max(clade_size)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  mutate(pct_spp_measured = round(pct_spp_measured))%>%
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
  ylab("Correlation with Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  # scale_fill_manual(values = c("Func.Uniq."="hotpink",
  #                              "NND(trait)"= "deepskyblue3",
  #                              "ED(trait)"= "skyblue",
  #                              "NND(time)" ="darkmagenta",
  #                              "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


combined_phy_scale_plot <- ggarrange(phy_scale_fu_plot,
                                     phy_scale_fd_plot,
                          ncol = 2,
                          common.legend = FALSE,
                          legend = "bottom",labels = c("A","B"))

ggsave(filename = "figures/combined_phy_scale_plot.jpg",
       plot = combined_phy_scale_plot,
       height = 6,
       width = 12,
       units = "in",
       dpi = 300)

ggsave(filename = "figures/combined_phy_scale_plot.svg",
       plot = combined_phy_scale_plot,
       height = 6,
       width = 12,
       units = "in",
       dpi = 300)


#clade age

clade_age_fd_plot <-
phy_scale_output$out_cor %>%
  filter(var1 == "fd_all",
         var2 %in% c("mpd_time","mpd_trait")) %>%
  mutate(pct_time_measured = clade_crown_age/max(clade_crown_age)*100)%>%
  mutate(var2 = case_when(var2 == "fd_all" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "MPD(trait)","MPD(time)"))%>%
  mutate(pct_time_measured = round(pct_time_measured))%>%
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
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())

clade_age_fu_plot <-
phy_scale_output$out_cor %>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  mutate(pct_time_measured = clade_crown_age/max(clade_crown_age)*100)%>%
  mutate(pct_time_measured = round(pct_time_measured))%>%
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
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  # scale_fill_manual(values = c("Func.Uniq."="hotpink",
  #                              "NND(trait)"= "deepskyblue3",
  #                              "ED(trait)"= "skyblue",
  #                              "NND(time)" ="darkmagenta",
  #                              "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())


combined_phy_scale_time_plot <- ggarrange(clade_age_fu_plot,
                                     clade_age_fd_plot,
                                     ncol = 2,
                                     common.legend = FALSE,
                                     legend = "bottom",labels = c("A","B"))

ggsave(filename = "figures/combined_phy_scale_time_plot.jpg",
       plot = combined_phy_scale_time_plot,
       height = 6,
       width = 12,
       units = "in",
       dpi = 300)

ggsave(filename = "figures/combined_phy_scale_time_plot.svg",
       plot = combined_phy_scale_time_plot,
       height = 6,
       width = 12,
       units = "in",
       dpi = 300)


################################################################

# sim 1c: how many traits?


if(!file.exists("simulation_outputs/n_traits_output_20_traits.RDS")){

  n_traits_output_20_traits <- simulate_correlation_gradient(max_measured = 20,
                                                      n_trees = 100,
                                                      n_tips = 100,
                                                      n_years = 1000,
                                                      seed = 2005,
                                                      sigma_vector = c(0, .001, .005, .01, .1, 1))

  saveRDS(n_traits_output_20_traits,file = "simulation_outputs/n_traits_output_20_traits.RDS")

}else{

  n_traits_output_20_traits <- readRDS("simulation_outputs/n_traits_output_20_traits.RDS")

}


if(!file.exists("simulation_outputs/n_traits_output_15_traits.RDS")){

  n_traits_output_15_traits <- simulate_correlation_gradient(max_measured = 15,
                                                      n_trees = 100,
                                                      n_tips = 100,
                                                      n_years = 1000,
                                                      seed = 2005,
                                                      sigma_vector = c(0, .001, .005, .01, .1, 1))

  saveRDS(n_traits_output_15_traits,file = "simulation_outputs/n_traits_output_15_traits.RDS")

}else{

  n_traits_output_15_traits <- readRDS("simulation_outputs/n_traits_output_15_traits.RDS")

}

if(!file.exists("simulation_outputs/n_traits_output_10_traits.RDS")){

  n_traits_output_10_traits <- simulate_correlation_gradient(max_measured = 10,
                                                      n_trees = 100,
                                                      n_tips = 100,
                                                      n_years = 1000,
                                                      seed = 2005,
                                                      sigma_vector = c(0, .001, .005, .01, .1, 1))

  saveRDS(n_traits_output_10_traits,file = "simulation_outputs/n_traits_output_10_traits.RDS")

}else{

  n_traits_output_10_traits <- readRDS("simulation_outputs/n_traits_output_10_traits.RDS")

}


if(!file.exists("simulation_outputs/n_traits_output_5_traits.RDS")){

  n_traits_output_5_traits <- simulate_correlation_gradient(max_measured = 5,
                                                      n_trees = 100,
                                                      n_tips = 100,
                                                      n_years = 1000,
                                                      seed = 2005,
                                                      sigma_vector = c(0, .001, .005, .01, .1, 1))

  saveRDS(n_traits_output_5_traits,file = "simulation_outputs/n_traits_output_5_traits.RDS")

}else{

  n_traits_output_5_traits <- readRDS("simulation_outputs/n_traits_output_5_traits.RDS")

}



n5_plot <-
  n_traits_output_5_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_fill_manual(values = c("Func.Uniq."="hotpink",
                               "NND(trait)"= "deepskyblue3",
                               "ED(trait)"= "skyblue",
                               "NND(time)" ="darkmagenta",
                               "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("5 Traits")


n10_plot <-
  n_traits_output_10_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_fill_manual(values = c("Func.Uniq."="hotpink",
                               "NND(trait)"= "deepskyblue3",
                               "ED(trait)"= "skyblue",
                               "NND(time)" ="darkmagenta",
                               "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("10 Traits")

n15_plot <-
  n_traits_output_15_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_fill_manual(values = c("Func.Uniq."="hotpink",
                               "NND(trait)"= "deepskyblue3",
                               "ED(trait)"= "skyblue",
                               "NND(time)" ="darkmagenta",
                               "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("15 Traits")

n20_plot <-
  n_traits_output_20_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Uniqueness")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_fill_manual(values = c("Func.Uniq."="hotpink",
                               "NND(trait)"= "deepskyblue3",
                               "ED(trait)"= "skyblue",
                               "NND(time)" ="darkmagenta",
                               "ED(time)" = "purple"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("20 Traits")

n5_fd_plot <-
  n_traits_output_5_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_fill_manual(values = c("Func.Dist."="hotpink",
                               "MPD(trait)"= "deepskyblue3",
                               "MPD(time)" = "darkmagenta"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("5 Traits")

n10_fd_plot <-
  n_traits_output_10_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_fill_manual(values = c("Func.Dist."="hotpink",
                               "MPD(trait)"= "deepskyblue3",
                               "MPD(time)" = "darkmagenta"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("10 Traits")

n15_fd_plot <-
  n_traits_output_15_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_fill_manual(values = c("Func.Dist."="hotpink",
                               "MPD(trait)"= "deepskyblue3",
                               "MPD(time)" = "darkmagenta"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("15 Traits")

n20_fd_plot <-
  n_traits_output_20_traits$out_cor %>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  group_by(pct_traits_measured,sigma,var2) %>%
  summarize(mean_value = mean(value),
            sd_value = sd(value)) %>%
  ggplot(mapping = aes(x = pct_traits_measured,
                       y = mean_value,
                       color = var2))+
  geom_point()+
  geom_smooth(se = FALSE)+
  geom_ribbon(mapping = aes(ymin = mean_value-sd_value,
                            ymax=mean_value+sd_value,
                            fill=var2),
              alpha = 0.3,
              color=NA)+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Correlation with Total Functional Distinctiveness")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_fill_manual(values = c("Func.Dist."="hotpink",
                               "MPD(trait)"= "deepskyblue3",
                               "MPD(time)" = "darkmagenta"))+
  theme_bw()+
  scale_x_continuous(expand = c(0,0))+
  scale_y_continuous(expand = c(0,0))+
  theme(legend.title = element_blank())+
  ggtitle("20 Traits")



# bump plots
library(ggbump)

bump5 <-
n_traits_output_5_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_y_reverse()+
  ggtitle("5 Traits")

bump10 <-
  n_traits_output_10_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_y_reverse()+
  ggtitle("10 Traits")

bump15 <-
  n_traits_output_15_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_y_reverse()+
  ggtitle("15 Traits")

bump20 <-
  n_traits_output_20_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fu_all",
         var2 %in% c("fu_sampled","ed_time","ed_trait","nnd_time","nnd_trait")) %>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fu_sampled" ~ "Func.Uniq.",
                          var2 == "ed_time" ~ "ED(time)",
                          var2 == "ed_trait" ~ "ED(trait)",
                          var2 == "nnd_time" ~ "NND(time)",
                          var2 == "nnd_trait" ~ "NND(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Uniq.","NND(trait)","ED(trait)","NND(time)","ED(time)"))%>%
  #group_by(tree,n_traits_measured,sigma)%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Uniq."="hotpink",
                                "NND(trait)"="deepskyblue3",
                                "ED(trait)"= "skyblue",
                                "NND(time)" ="darkmagenta",
                                "ED(time)" = "purple"))+
  scale_y_reverse()+
  ggtitle("20 Traits")



combined_bump_plot <- ggarrange(bump5+
                                  ylab("Relative Performance")+
                                  scale_y_reverse(breaks = c(1,3,5),
                                                  labels = c("1" = "Best", "3" = "",
                                                             "5" = "Worst"))+
                                  scale_x_continuous(limits = c(0,100)),
          bump10+
            ylab("Relative Performance")+
            scale_y_reverse(breaks = c(1,3,5),
                            labels = c("1" = "Best", "3" = "",
                                       "5" = "Worst"))+
            scale_x_continuous(limits = c(0,100)),
          bump15+
            ylab("Relative Performance")+
            scale_y_reverse(breaks = c(1,3,5),
                            labels = c("1" = "Best", "3" = "",
                                       "5" = "Worst"))+
            scale_x_continuous(limits = c(0,100)),
          bump20+
            ylab("Relative Performance")+
            scale_y_reverse(breaks = c(1,3,5),
                            labels = c("1" = "Best", "3" = "",
                                       "5" = "Worst"))+
            scale_x_continuous(limits = c(0,100)),
          ncol = 1,
          common.legend = TRUE,
          legend = "bottom",
          labels = c("A","B","C","D"))


ggsave(filename = "figures/combined_bump_plot.jpg",
       plot = combined_bump_plot,
       height = 8,
       width = 8,
       units = "in",
       dpi = 300)

ggsave(filename = "figures/combined_bump_plot.svg",
       plot = combined_bump_plot,
       height = 12,
       width = 6,
       units = "in",
       dpi = 300)

# MPD Bump

bump5_mpd <-
  n_traits_output_5_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  #group_by(tree,n_traits_measured,sigma)%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_y_reverse()+
  ggtitle("5 Traits")

bump10_mpd <-
  n_traits_output_10_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  #group_by(tree,n_traits_measured,sigma)%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_y_reverse()+
  ggtitle("10 Traits")

bump15_mpd <-
  n_traits_output_15_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  #group_by(tree,n_traits_measured,sigma)%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_y_reverse()+
  ggtitle("15 Traits")

bump20_mpd <-
  n_traits_output_20_traits$out_cor %>%
  # filter(sigma==0.005,
  #        n_traits_measured==3)%>%
  #filter(sigma <= 0.005)%>%
  filter(var1 == "fd_all",
         var2 %in% c("fd_sampled","mpd_time","mpd_trait")) %>%
  #group_by(tree,n_traits_measured,sigma)%>%
  group_by(var2,n_traits_measured,sigma)%>%
  summarise(value = median(value,na.rm = TRUE),
            mean_value = mean(value,na.rm=TRUE))%>%
  ungroup()%>%
  group_by(n_traits_measured,sigma)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  ungroup()%>%
  mutate(pct_traits_measured = n_traits_measured/max(n_traits_measured)*100)%>%
  mutate(var2 = case_when(var2 == "fd_sampled" ~ "Func.Dist.",
                          var2 == "mpd_time" ~ "MPD(time)",
                          var2 == "mpd_trait" ~ "MPD(trait)"))%>%
  mutate(var2 = fct_relevel(var2, "Func.Dist.","MPD(trait)","MPD(time)"))%>%
  #mutate(relative_sigma = (sigma^2*n_traits_output_.1k$sampling_md$n_trees)/root_sigma) %>% #not sure this is the best way to show it
  ggplot(mapping = aes(x=pct_traits_measured,
                       y = rank,
                       color=var2))+
  geom_bump(linewidth = 2)+
  theme_bw()+
  theme(legend.title = element_blank())+
  facet_wrap(~sigma,nrow=1,labeller=as_labeller(function(x) paste('\u03C3\u2032 =', x)))+
  xlab("Traits Measured (%)")+
  ylab("Relative Rank")+
  scale_color_manual(values = c("Func.Dist."="hotpink",
                                "MPD(trait)"= "deepskyblue3",
                                "MPD(time)" = "darkmagenta"))+
  scale_y_reverse()+
  ggtitle("20 Traits")




combined_bump_mpd_plot <- ggarrange(bump5_mpd+
                                      ylab("Relative Performance")+
                                      scale_y_reverse(breaks = c(1,2,3),
                                                      labels = c("1" = "Best", "2" = "",
                                                                 "3" = "Worst"))+
                                      scale_x_continuous(limits = c(0,100)),
                                bump10_mpd+
                                  ylab("Relative Performance")+
                                  scale_y_reverse(breaks = c(1,2,3),
                                                  labels = c("1" = "Best", "2" = "",
                                                             "3" = "Worst"))+
                                  scale_x_continuous(limits = c(0,100)),
                                bump15_mpd+
                                  ylab("Relative Performance")+
                                  scale_y_reverse(breaks = c(1,2,3),
                                                  labels = c("1" = "Best", "2" = "",
                                                             "3" = "Worst"))+
                                  scale_x_continuous(limits = c(0,100)),
                                bump20_mpd+
                                  ylab("Relative Performance")+
                                  scale_y_reverse(breaks = c(1,2,3),
                                                  labels = c("1" = "Best", "2" = "",
                                                             "3" = "Worst"))+
                                  scale_x_continuous(limits = c(0,100)),
                                ncol = 1,
                                common.legend = TRUE,
                                legend = "bottom",labels = c("A","B","C","D"))


ggsave(filename = "figures/combined_bump_mpd_plot.jpg",
       plot = combined_bump_mpd_plot,
       height = 8,
       width = 8,
       units = "in",
       dpi = 300)

ggsave(filename = "figures/combined_bump_mpd_plot.svg",
       plot = combined_bump_mpd_plot,
       height = 12,
       width = 6,
       units = "in",
       dpi = 300)




# Bump min and mean

  combined_bump_nnd_and_mpd <- ggarrange(bump10+
                                           ggtitle(NULL)+
                                           ylab("Relative Performance")+
                                           scale_y_reverse(breaks = c(1,3,5),
                                                           labels = c("1" = "Best", "3" = "",
                                                                      "5" = "Worst")),
            bump10_mpd+
              ggtitle(NULL)+
              ylab("Relative Performance")+
              scale_y_reverse(breaks = c(1,2,3),
                              labels = c("1" = "Best", "2" = "",
                                         "3" = "Worst")),
            ncol = 1,
            labels = c("A","B"))



  ggsave(filename = "figures/combined_bump_nnd_and_mpd.jpg",
         plot = combined_bump_nnd_and_mpd,
         height = 6,
         width = 8,
         units = "in",
         dpi = 300)

  ggsave(filename = "figures/combined_bump_nnd_and_mpd.svg",
         plot = combined_bump_nnd_and_mpd,
         height = 6,
         width = 8,
         units = "in",
         dpi = 300)

# code to summarize/plot diversity metric rasters


#Load packages

  library(arrow)
  library(tidyverse)
  library(terra)
  library(ggplot2)
  library(tidyterra)
  library(ggpubr)
  library(colorspace)
  library(sf)


# Load template raster

  template <- rast("spatial_data/template/template.tif")
  values(template) <- NA

# Load continent polygons
  land <- sf::st_read("spatial_data/countries/gadm_land_1km_buffer.gpkg")

#############################################
# Unique trait rasters


  # unique traits  - mammals

#  mammals_unique <- open_dataset("spatial_data/output/pd_and_fd_tidy/unique_traits/mammals/") %>%
    mammals_unique <- open_dataset("spatial_data/output/pd_and_fd_tidy/unique_traits/mammals_no_pca//") %>%

    group_by(cell) %>%
    summarise(mean_pd_time = mean(pd_time),
              mean_pdi_time = mean(pdi_time),
              mean_pd_trait = mean(pd_trait),
              mean_pdi_trait = mean(pdi_trait),
              mean_fd = mean(fd),
              sd_pd_time = sd(pd_time),
              sd_pdi_time = sd(pdi_time),
              sd_pd_trait = sd(pd_trait),
              sd_pdi_trait = sd(pdi_trait),
              sd_fd = sd(fd)) %>%
    collect()


  # Richness

  mammals_unique <- open_dataset("spatial_data/mammals/mammal_tidy/") %>%
    group_by(cell) %>%
    summarise(richness = n()) %>%
    collect()%>%
    right_join(mammals_unique)


  # Trait

  mammals_pd_unique_trait_mean <- template
  mammals_pd_unique_trait_mean[mammals_unique$cell] <- mammals_unique$mean_pd_trait

  # Time

  mammals_pd_time_mean <- template
  mammals_pd_time_mean[mammals_unique$cell] <- mammals_unique$mean_pd_time

  # FD
  mammals_fd_unique_traits_mean <- template
  mammals_fd_unique_traits_mean[mammals_unique$cell] <- mammals_unique$mean_fd

  # Richness

  mammals_richness <- template
  mammals_richness[mammals_unique$cell] <- mammals_unique$richness


  # unique traits  - birds

  birds_unique <- open_dataset("spatial_data/output/pd_and_fd_tidy/unique_traits/birds/") %>%
    group_by(cell) %>%
    summarise(mean_pd_time = mean(pd_time),
              mean_pdi_time = mean(pdi_time),
              mean_pd_trait = mean(pd_trait),
              mean_pdi_trait = mean(pdi_trait),
              mean_fd = mean(fd),
              sd_pd_time = sd(pd_time),
              sd_pdi_time = sd(pdi_time),
              sd_pd_trait = sd(pd_trait),
              sd_pdi_trait = sd(pdi_trait),
              sd_fd = sd(fd)) %>%
    collect()

  # Richness

  birds_unique <- open_dataset("spatial_data/birds/bird_tidy/") %>%
    group_by(cell) %>%
    summarise(richness = n()) %>%
    collect()%>%
    right_join(birds_unique)


  # Trait

  birds_pd_unique_trait_mean <- template
  birds_pd_unique_trait_mean[birds_unique$cell] <- birds_unique$mean_pd_trait

  # Time

  birds_pd_time_mean <- template
  birds_pd_time_mean[birds_unique$cell] <- birds_unique$mean_pd_time


  # FD

  birds_fd_unique_traits_mean <- template
  birds_fd_unique_traits_mean[birds_unique$cell] <- birds_unique$mean_fd

  # Richness

  birds_richness <- template
  birds_richness[birds_unique$cell] <- birds_unique$richness


##########################################################################


  # Unique trait figures


  # Correlations

    mammal_corrs <- mammals_unique %>%
      dplyr::select(richness,mean_pd_time,mean_pd_trait,mean_fd) %>%
      scale() %>%
      cor(use = "complete.obs") %>%
    round(digits = 4)

    bird_corrs <- birds_unique %>%
      dplyr::select(richness,mean_pd_time,mean_pd_trait,mean_fd) %>%
      scale() %>%
      cor(use = "complete.obs") %>%
      round(digits = 4)

  # Rank corrs

mammal_ranks <-  mammals_unique %>%
      dplyr::select(cell,richness,mean_pd_time,mean_pd_trait,mean_fd) %>%
      pivot_longer(cols = 2:5,names_to = "metric") %>%
      group_by(metric)%>%
      arrange(-value)%>%
      mutate(rank = row_number())%>%
      group_by(cell)%>%
      dplyr::select(cell,metric,rank)%>%
      pivot_wider(names_from = "metric",values_from = "rank")%>%
  ungroup()


mammal_rank_corrs_kendall <- mammal_ranks %>%
  dplyr::select(-cell)%>%
  cor(use = "complete.obs",method = "kendall") %>%
  round(digits = 4)


mammal_rank_corrs_spearman <- mammal_ranks %>%
  dplyr::select(-cell)%>%
  cor(use = "complete.obs",method = "spearman") %>%
  round(digits = 4)

write.csv(x = mammal_corrs,
          file = "tables/spatial_metric_correlations_mammals.csv",
          row.names = TRUE)

write.csv(x = mammal_rank_corrs_spearman,
          file = "tables/spatial_metric_rank_correlations_mammals.csv",
          row.names = TRUE)


bird_ranks <-  birds_unique %>%
  dplyr::select(cell,richness,mean_pd_time,mean_pd_trait,mean_fd) %>%
  pivot_longer(cols = 2:5,names_to = "metric") %>%
  group_by(metric)%>%
  arrange(-value)%>%
  mutate(rank = row_number())%>%
  group_by(cell)%>%
  dplyr::select(cell,metric,rank)%>%
  pivot_wider(names_from = "metric",values_from = "rank")%>%
  ungroup()


bird_rank_corrs_kendall <- bird_ranks %>%
  dplyr::select(-cell)%>%
  cor(use = "complete.obs",method = "kendall") %>%
  round(digits = 4)


bird_rank_corrs_spearman <- bird_ranks %>%
  dplyr::select(-cell)%>%
  cor(use = "complete.obs",method = "spearman") %>%
  round(digits = 4)

write.csv(x = bird_corrs,
          file = "tables/spatial_metric_correlations_birds.csv",
          row.names = TRUE)

write.csv(x = bird_rank_corrs_spearman,
          file = "tables/spatial_metric_rank_correlations_birds.csv",
          row.names = TRUE)

# mammals - time vs trait vs function rasters

  mammal_fd_unique_plot <-
    ggplot()+
    geom_spatraster(data = mammals_fd_unique_traits_mean %>%
                      scale(center = FALSE),na.rm = TRUE)+
    scale_fill_viridis_c(na.value = "transparent")+
    geom_sf()+
    theme_bw()+ggtitle("Mammal FD")+
    scale_fill_continuous_sequential(
      #palette="AgSunset",
      #palette="PurpleBlue",
      palette="RdPu",
      na.value = "transparent")


  mammal_pd_unique_trait_mean_plot <- ggplot()+
    geom_spatraster(data = mammals_pd_unique_trait_mean %>%
                      scale(center = FALSE),na.rm = TRUE)+
    scale_fill_viridis_c(na.value = "transparent")+
    geom_sf()+
    theme_bw()+
    ggtitle("Mammal PD trait")+
    scale_fill_continuous_sequential(
      #palette="AgSunset",
      #palette="PurpleBlue",
      palette="RdPu",
      na.value = "transparent")


  mammal_pd_time_mean_plot <- ggplot()+
    geom_spatraster(data = mammals_pd_time_mean %>%
                      scale(center = FALSE),na.rm = TRUE)+
    scale_fill_viridis_c(na.value = "transparent")+
    geom_sf()+
    theme_bw()+
    ggtitle("Mammal PD time")+
    scale_fill_continuous_sequential(
      #palette="AgSunset",
      #palette="PurpleBlue",
      palette="RdPu",
      na.value = "transparent")

  ggarrange(mammal_pd_time_mean_plot,
            mammal_pd_unique_trait_mean_plot,
            mammal_fd_unique_plot,
            common.legend = FALSE,ncol = 1)


  mammal_pd_diff_unique_plot <- ggplot()+
    geom_spatraster(data = mammals_pd_time_mean %>%
                      scale(center = FALSE) -
                      mammals_pd_unique_trait_mean %>%
                      scale(center = FALSE),
                    na.rm = TRUE)+
    scale_fill_gradient2(high = "darkmagenta",
                         mid = "white",
                         low = "deepskyblue3",
                         midpoint = 0,
                         na.value = "transparent",
                         name = bquote(PD[time] - PD[trait]))+
    geom_sf(data = land,
            color="black",
            fill="transparent")+
    theme_bw()+
    ggtitle("Mammals")


  mammal_pd_fr_diff_unique_plot <- ggplot()+
    geom_spatraster(data = mammals_fd_unique_traits_mean %>%
                      scale(center = FALSE) -
                      mammals_pd_unique_trait_mean %>%
                      scale(center = FALSE),
                    na.rm = TRUE)+
    scale_fill_gradient2(high = "hotpink",
                         mid = "white",
                         low = "deepskyblue3",
                         midpoint = 0,
                         na.value = "transparent",
                         name = bquote(FRic - PD[trait]))+
    geom_sf(data = land,
            color="black",
            fill="transparent")+
    theme_bw()+
    ggtitle("Mammals")


  # birds - time vs trait vs function rasters

  bird_fr_plot <- ggplot()+
    geom_spatraster(data = birds_fd_unique_traits_mean %>%
                      scale(center = FALSE),na.rm = TRUE)+
    scale_fill_viridis_c(na.value = "transparent")+
    geom_sf()+
    theme_bw()+ggtitle("bird FD")+
    scale_fill_continuous_sequential(
      #palette="AgSunset",
      #palette="PurpleBlue",
      palette="RdPu",
      na.value = "transparent")

  bird_pd_time_plot <- ggplot()+
    geom_spatraster(data = birds_pd_time_mean %>%
                      scale(center = FALSE),na.rm = TRUE)+
    scale_fill_viridis_c(na.value = "transparent")+
    geom_sf()+
    theme_bw()+
    ggtitle("Bird PD time")+
    scale_fill_continuous_sequential(
      #palette="AgSunset",
      #palette="PurpleBlue",
      palette="RdPu",
      na.value = "transparent")


  bird_pd_unique_trait_mean_plot <- ggplot()+
    geom_spatraster(data = birds_pd_unique_trait_mean %>%
                      scale(center=FALSE),na.rm = TRUE)+
    scale_fill_viridis_c(na.value = "transparent")+
    geom_sf()+
    theme_bw()+
    ggtitle("Bird PD trait")+
    scale_fill_continuous_sequential(
      #palette="AgSunset",
      #palette="PurpleBlue",
      palette="RdPu",
      na.value = "transparent")


  ggarrange(bird_pd_time_plot,
            bird_pd_unique_trait_mean_plot)


  bird_pd_diff_unique_plot <- ggplot()+
    geom_spatraster(data = birds_pd_time_mean %>%
                      scale(center = FALSE)-birds_pd_unique_trait_mean %>%
                      scale(center = FALSE),na.rm = TRUE)+
    scale_fill_gradient2(high = "darkmagenta",
                         mid = "white",
                         low = "deepskyblue3",
                         midpoint = 0,
                         na.value = "transparent",
                         name = bquote(PD[time] - PD[trait]))+
    geom_sf(data = land,
            color="black",
            fill="transparent")+
    theme_bw()+
    ggtitle("Birds")

  bird_pd_fr_diff_unique_plot <- ggplot()+
    geom_spatraster(data = birds_fd_unique_traits_mean %>%
                      scale(center = FALSE) -
                      birds_pd_unique_trait_mean %>%
                      scale(center = FALSE),
                    na.rm = TRUE)+
    scale_fill_gradient2(high = "hotpink",
                         mid = "white",
                         low = "deepskyblue3",
                         midpoint = 0,
                         na.value = "transparent",
                         name = bquote("FRic - PD"[trait]))+
    geom_sf(data = land,
            color="black",
            fill="transparent")+
    theme_bw()+
    ggtitle("Birds")


  # Birds and mammals

  diff_time_pd_tall <- ggarrange(mammal_pd_diff_unique_plot,
                            bird_pd_diff_unique_plot,
                            common.legend = TRUE,
                            legend = "right",
                            ncol = 1)

  diff_time_pd <- ggarrange(mammal_pd_diff_unique_plot,
                                 bird_pd_diff_unique_plot,
                                 common.legend = TRUE,
                                 legend = "right",
                                 ncol = 2,nrow=1)



  bm_pd_time <- ggarrange(mammal_pd_time_mean_plot,
                         bird_pd_time_plot,
                         common.legend = TRUE,
                         legend = "right",
                         nrow = 1,
                         ncol = 2)

  bm_pd_trait <-ggarrange(mammal_pd_unique_trait_mean_plot,
                          bird_pd_unique_trait_mean_plot,
                          common.legend = TRUE,
                          legend = "right",
                          nrow = 1,
                          ncol = 2)


  pd_difference_figure <- ggarrange(bm_pd_time,
                                    bm_pd_trait,
                                    diff_time_pd,
                                    nrow = 3,
                                    ncol = 1)

  ggsave(plot = pd_difference_figure,
         filename = "figures/pd_trait_vs_time_spatialv.jpg",
         width = 10,
         height = 8,
         dpi = 300,
         units = "in")

  # Combined Comparison Plot


  combined_pd_diff <-
    ggarrange(bird_pd_diff_unique_plot,
              mammal_pd_diff_unique_plot,
              ncol = 1,
              legend = "bottom",
              common.legend = TRUE,
              labels = c("A","C"))


  combined_pd_fr_diff <-
  ggarrange(bird_pd_fr_diff_unique_plot,
            mammal_pd_fr_diff_unique_plot,
            ncol = 1,
            legend = "bottom",
            common.legend = TRUE,
            labels = c("B","D"))


  combined_diffs_plot <-
    ggarrange(combined_pd_diff,
              combined_pd_fr_diff,
              nrow = 1)

  ggsave(plot = combined_diffs_plot,
         filename = "figures/pdtime_vs_pdtrait_vs_fric.jpg",
         width = 10,
         height = 8,
         dpi = 300,
         units = "in")

###################################################################


  hotspot_threshold_quantile = 0.95
  #hotspot_threshold_quantile = 0.7

  # Does it change the location of hotspots?


  mammals_pd_time_hotspot <- template
  mammals_pd_time_hotspot[  mammals_unique %>%
                                   filter(mean_pd_time >= quantile(mean_pd_time,
                                                                   hotspot_threshold_quantile)) %>%
                                   pull(cell)] <- 1

  mammals_pd_trait_hotspot <- template
  mammals_pd_trait_hotspot[  mammals_unique %>%
                                    filter(mean_pd_trait >= quantile(mean_pd_trait,
                                                                     hotspot_threshold_quantile)) %>%
                                    pull(cell)] <- 1

  mammals_fric_hotspot <- template
  mammals_fric_hotspot[  mammals_unique %>%
                               filter(mean_fd >= quantile(mean_fd,
                                                                hotspot_threshold_quantile,na.rm=TRUE)) %>%
                               pull(cell)] <- 1

  mammals_richness_hotspot <- template
  mammals_richness_hotspot[  mammals_unique %>%
                           filter(richness >= quantile(richness,
                                                      hotspot_threshold_quantile,na.rm=TRUE)) %>%
                           pull(cell)] <- 1

  plot(mammals_pd_time_hotspot)
  plot(mammals_pd_trait_hotspot)
  plot(mammals_fric_hotspot)
  plot(mammals_richness_hotspot)

  mammal_hotspots_combined <-
  mammals_pd_time_hotspot %>%
    terra::as.polygons() %>%
    st_as_sf() %>%
    mutate(`Metric` = 'PD(time)') %>%
    bind_rows(mammals_pd_trait_hotspot %>%
                terra::as.polygons() %>%
                st_as_sf() %>%
                mutate(`Metric` = 'PD(trait)')) %>%
    bind_rows(mammals_fric_hotspot %>%
                terra::as.polygons() %>%
                st_as_sf() %>%
                mutate(`Metric` = 'FRic'))%>%
    bind_rows(mammals_richness_hotspot %>%
                terra::as.polygons() %>%
                st_as_sf() %>%
                mutate(`Metric` = 'Richness'))%>%
    dplyr::select(-bio1)





  birds_pd_time_hotspot <- template
  birds_pd_time_hotspot[  birds_unique %>%
                                 filter(mean_pd_time>=quantile(mean_pd_time,
                                                               hotspot_threshold_quantile)) %>%
                                 pull(cell)] <- 1

  birds_pd_trait_hotspot <- template
  birds_pd_trait_hotspot[  birds_unique %>%
                                  filter(mean_pd_trait>=quantile(mean_pd_trait,
                                                                 hotspot_threshold_quantile)) %>%
                                  pull(cell)] <- 1

  birds_fric_hotspot <- template
  birds_fric_hotspot[  birds_unique %>%
                           filter(mean_fd >= quantile(mean_fd,
                                                      hotspot_threshold_quantile,na.rm=TRUE)) %>%
                           pull(cell)] <- 1

  birds_richness_hotspot <- template
  birds_richness_hotspot[  birds_unique %>%
                               filter(richness >= quantile(richness,
                                                          hotspot_threshold_quantile,na.rm=TRUE)) %>%
                               pull(cell)] <- 1

  plot(birds_pd_time_hotspot)
  plot(birds_pd_trait_hotspot)
  plot(birds_fric_hotspot)
  plot(birds_richness_hotspot)



  bird_hotspots_combined <-
    birds_pd_time_hotspot %>%
    terra::as.polygons() %>%
    st_as_sf() %>%
    mutate(`Metric` = 'PD(time)') %>%
    bind_rows(birds_pd_trait_hotspot %>%
                terra::as.polygons() %>%
                st_as_sf() %>%
                mutate(`Metric` = 'PD(trait)')) %>%
    bind_rows(birds_fric_hotspot %>%
                terra::as.polygons() %>%
                st_as_sf() %>%
                mutate(`Metric` = 'FRic'))%>%
    bind_rows(birds_richness_hotspot %>%
                terra::as.polygons() %>%
                st_as_sf() %>%
                mutate(`Metric` = 'Richness'))%>%
    dplyr::select(-bio1)



  mammal_pd_hotspots <- ggplot()+
    geom_sf(data = land,
            fill="transparent",
            color="black")+
    geom_sf(data =mammal_hotspots_combined %>%
              filter(Metric %in% c("PD(time)","PD(trait)")),
            mapping = aes(fill=Metric),
            alpha=0.5,
            color="transparent")+
    scale_fill_manual(values = c("FRic"="hotpink",
                                 "PD(trait)"= "deepskyblue3",
                                 "PD(time)" ="darkmagenta",
                                 "Richness" = "lightgrey"))+
    theme_bw()


  mammal_hotspots_all <- ggplot()+
    geom_sf(data = land,
            fill="transparent",
            color="black")+
    geom_sf(data =mammal_hotspots_combined
            #%>% filter(Metric %in% c("PD(time)","PD(trait)"))
            ,
            mapping = aes(fill=Metric),
            alpha=0.5,
            color="transparent")+
    scale_fill_manual(values = c("FRic"="hotpink",
                                 "PD(trait)"= "deepskyblue3",
                                 "PD(time)" ="darkmagenta",
                                 "Richness" = "lightgrey"))+
    theme_bw()


  bird_pd_hotspots <- ggplot()+
    geom_sf(data = land,
            fill="transparent",
            color="black")+
    geom_sf(data = bird_hotspots_combined %>%
              filter(Metric %in% c("PD(time)","PD(trait)")),
            mapping = aes(fill=Metric),
            alpha=0.5,
            color="transparent")+
    scale_fill_manual(values = c("FRic"="hotpink",
                                 "PD(trait)"= "deepskyblue3",
                                 "PD(time)" ="darkmagenta",
                                 "Richness" = "lightgrey"))+
    theme_bw()

  bird_hotspots_all <- ggplot()+
    geom_sf(data = land,
            fill="transparent",
            color="black")+
    geom_sf(data = bird_hotspots_combined
            # %>% filter(Metric %in% c("PD(time)","PD(trait)"))
            ,
            mapping = aes(fill=Metric),
            alpha=0.5,
            color="transparent")+
    scale_fill_manual(values = c("FRic"="hotpink",
                                 "PD(trait)"= "deepskyblue3",
                                 "PD(time)" ="darkmagenta",
                                 "Richness" = "lightgrey"))+
    theme_bw()


  # Euler plots

    library(eulerr)
    source("R/ggeulerr.R")
    source("R/format_for_euler.R")

  set.seed(2005)
  mammal_euler <-
    mammals_unique %>%
      mutate(`PD(time)` = case_when(mean_pd_time >= quantile(mean_pd_time,
                                                                  hotspot_threshold_quantile) ~ 1,.default = 0)) %>%
      mutate(`PD(trait)` = case_when(mean_pd_trait >= quantile(mean_pd_trait,
                                                                  hotspot_threshold_quantile) ~ 1,.default = 0)) %>%
      mutate(FRic = case_when(mean_fd >= quantile(mean_fd,
                                                                  hotspot_threshold_quantile,na.rm=TRUE) ~ 1,.default = 0)) %>%
      mutate(Richness = case_when(richness >= quantile(richness,
                                                                  hotspot_threshold_quantile) ~ 1,.default = 0)) %>%
      dplyr::select(cell,
                    `PD(time)`,
                    `PD(trait)`,
             FRic,
             Richness) %>%
      column_to_rownames("cell") %>%
      format_for_euler(percentage = TRUE)%>%
      round(digits = 0)%>%
    ggeulerr(shape = "ellipse")
  # euler(shape = "ellipse"
  #   #shape = "circle"
  #   )

  set.seed(2005)
  bird_euler <-
    birds_unique %>%
    mutate(`PD(time)` = case_when(mean_pd_time >= quantile(mean_pd_time,
                                                           hotspot_threshold_quantile) ~ 1,.default = 0)) %>%
    mutate(`PD(trait)` = case_when(mean_pd_trait >= quantile(mean_pd_trait,
                                                             hotspot_threshold_quantile) ~ 1,.default = 0)) %>%
    mutate(FRic = case_when(mean_fd >= quantile(mean_fd,
                                                hotspot_threshold_quantile,na.rm=TRUE) ~ 1,.default = 0)) %>%
    mutate(Richness = case_when(richness >= quantile(richness,
                                                     hotspot_threshold_quantile) ~ 1,.default = 0)) %>%
    dplyr::select(cell,
                  `PD(time)`,
                  `PD(trait)`,
                  FRic,
                  Richness) %>%
    column_to_rownames("cell") %>%
    format_for_euler(percentage = TRUE)%>%
    round(digits = 0)%>%
    ggeulerr(shape = "ellipse")
  # euler(shape = "ellipse"
  #   #shape = "circle"
  #   )


mammal_euler_plot <-
mammal_euler +
  scale_fill_manual(values = c("FRic"="hotpink",
                               "PD(trait)"= "deepskyblue3",
                               "PD(time)" ="darkmagenta",
                               "Richness" = "lightgrey"))+
  theme_void()+
  labs(fill=NULL)

bird_euler_plot <-
bird_euler +
  scale_fill_manual(values = c("FRic"="hotpink",
                               "PD(trait)"= "deepskyblue3",
                               "PD(time)" ="darkmagenta",
                               "Richness" = "lightgrey"))+
  theme_void()+
  labs(fill=NULL)

combined_euler <-
ggarrange(bird_euler_plot+
            ggtitle("A. Birds"),
          mammal_euler_plot+
            ggtitle("B. Mammals"),
          common.legend = TRUE,
          heights = c(1,1),
          widths = c(1,1),
          ncol = 2,
          align = "hv",
          legend = "bottom")

ggsave(plot = combined_euler,
       filename = "figures/hotspots_euler.jpg",
       width = 8,
       height = 4,
       units = "in",
       dpi = 300)


combined_hotspots_plot <-
ggarrange(bird_pd_hotspots+
            ggtitle("A. Birds"),
          mammal_pd_hotspots+
            ggtitle("B. Mammals"),
          common.legend = TRUE,
          ncol = 1,
          legend = "bottom")

ggsave(plot = combined_hotspots_plot,
       filename = "figures/combined_hotspots_plot.jpg",
       width = 5,
       height = 5,
       units = "in",
       dpi = 300)


combined_euler_hotspot_plot <-
ggarrange(bird_euler_plot,
          mammal_euler_plot,
          common.legend = TRUE,
          heights = c(1,1),
          widths = c(1,1),
          ncol = 2,
          align = "hv",
          legend = "bottom")

combined_hotspots_and_euler <-
  ggarrange(combined_hotspots_plot,
            combined_euler_hotspot_plot,
            ncol=1,
            heights = c(2,1),
            widths = c(1,1))



ggsave(plot = combined_hotspots_and_euler,
       filename = "figures/combined_hotspots_and_euler.jpg",
       width = 3.8*2,
       height = 6*2,
       units = "in",
       dpi = 300)


all_hotspots_and_euler_combined <-
ggarrange(bird_hotspots_all + ggtitle("A Birds"),
          bird_euler_plot + ggtitle("B"),
          mammal_hotspots_all + ggtitle("C Mammals"),
          mammal_euler_plot + ggtitle("D"),
          ncol=2,
          nrow=2,
          heights = c(1,1),
          widths = c(1.5,1),
          common.legend = TRUE,
          legend = "bottom")

ggsave(plot = all_hotspots_and_euler_combined,
       filename = "figures/all_hotspots_and_euler_combined.jpg",
       width = 6,
       height = 5,
       units = "in",
       dpi = 300)



##########################################################################

# shared trait rasters

  # mammals

  mammals_shared <- open_dataset("spatial_data/output/pd_and_fd_tidy/shared_traits/mammals/") %>%
    group_by(cell) %>%
    summarise(mean_pd_time = mean(pd_time),
              mean_pdi_time = mean(pdi_time),
              mean_pd_trait = mean(pd_trait),
              mean_pdi_trait = mean(pdi_trait),
              mean_fd = mean(fd),
              sd_pd_time = sd(pd_time),
              sd_pdi_time = sd(pdi_time),
              sd_pd_trait = sd(pd_trait),
              sd_pdi_trait = sd(pdi_trait),
              sd_fd = sd(fd)) %>%
    collect()

  # Time

      mammals_pd_time_mean <- template
      mammals_pd_time_mean[mammals_shared$cell] <- mammals_shared$mean_pd_time

      mammals_pdi_time_mean <- template
      mammals_pdi_time_mean[mammals_shared$cell] <- mammals_shared$mean_pdi_time

  # FD
      mammals_fd_shared_traits_mean <- template
      mammals_fd_shared_traits_mean[mammals_shared$cell] <- mammals_shared$mean_fd

      plot(mammals_pd_time_mean)
      plot(mammals_pdi_time_mean)
      plot(mammals_fd_shared_traits_mean)

  # Trait

      mammals_pd_shared_trait_mean <- template
      mammals_pd_shared_trait_mean[mammals_shared$cell] <- mammals_shared$mean_pd_trait

      mammals_pdi_shared_trait_mean <- template
      mammals_pdi_shared_trait_mean[mammals_shared$cell] <- mammals_shared$mean_pdi_trait


      plot(mammals_pd_shared_trait_mean)
      plot(mammals_pdi_shared_trait_mean)

    # shared traits  - birds

      birds_shared <- open_dataset("spatial_data/output/pd_and_fd_tidy/shared_traits/birds/") %>%
        group_by(cell) %>%
        summarise(mean_pd_time = mean(pd_time),
                  mean_pdi_time = mean(pdi_time),
                  mean_pd_trait = mean(pd_trait),
                  mean_pdi_trait = mean(pdi_trait),
                  mean_fd = mean(fd),
                  sd_pd_time = sd(pd_time),
                  sd_pdi_time = sd(pdi_time),
                  sd_pd_trait = sd(pd_trait),
                  sd_pdi_trait = sd(pdi_trait),
                  sd_fd = sd(fd)) %>%
        collect()

      # Time

      birds_pd_time_mean <- template
      birds_pd_time_mean[birds_shared$cell] <- birds_shared$mean_pd_time

      birds_pdi_time_mean <- template
      birds_pdi_time_mean[birds_shared$cell] <- birds_shared$mean_pdi_time


    # FD
      birds_fd_shared_traits_mean <- template
      birds_fd_shared_traits_mean[birds_shared$cell] <- birds_shared$mean_fd


      plot(birds_pdi_time_mean)
      plot(birds_pd_time_mean)
      plot(birds_fd_shared_traits_mean)



      # Trait

      birds_pd_shared_trait_mean <- template
      birds_pd_shared_trait_mean[birds_shared$cell] <- birds_shared$mean_pd_trait

      birds_pdi_shared_trait_mean <- template
      birds_pdi_shared_trait_mean[birds_shared$cell] <- birds_shared$mean_pdi_trait


      plot(birds_pd_shared_trait_mean)
      plot(birds_pdi_shared_trait_mean)



###########################################################



  # Shared trait figures

# mammals - time vs trait vs function rasters

    mammal_fd_plot <-
      ggplot()+
      geom_spatraster(data = mammals_fd_shared_traits_mean %>%
                        scale(center = FALSE),na.rm = TRUE)+
      scale_fill_viridis_c(na.value = "transparent")+
      geom_sf()+
      theme_bw()+ggtitle("Mammal FD")+
      scale_fill_continuous_sequential(
        #palette="AgSunset",
        #palette="PurpleBlue",
        palette="RdPu",
        na.value = "transparent")

    mammal_pd_time_plot <- ggplot()+
      geom_spatraster(data = mammals_pd_time_mean %>%
                        scale(center = FALSE),na.rm = TRUE)+
      scale_fill_viridis_c(na.value = "transparent")+
      geom_sf()+
      theme_bw()+
      ggtitle("Mammal PD time")+
      scale_fill_continuous_sequential(
        #palette="AgSunset",
        #palette="PurpleBlue",
        palette="RdPu",
        na.value = "transparent")

    mammal_pdi_time_plot <- ggplot()+
      geom_spatraster(data = mammals_pdi_time_mean,na.rm = TRUE)+
      scale_fill_viridis_c(na.value = "transparent")+
      geom_sf()+
      theme_bw()+
      ggtitle("Mammal PDi time")+
      scale_fill_continuous_diverging(na.value = "transparent",
                                      palette="Blue-Red")

    mammal_pd_shared_trait_mean_plot <- ggplot()+
      geom_spatraster(data = mammals_pd_shared_trait_mean %>%
                        scale(center = FALSE),na.rm = TRUE)+
      scale_fill_viridis_c(na.value = "transparent")+
      geom_sf()+
      theme_bw()+
      ggtitle("Mammal PD trait")+
      scale_fill_continuous_sequential(
        #palette="AgSunset",
        #palette="PurpleBlue",
        palette="RdPu",
        na.value = "transparent")

    mammal_pdi_shared_trait_mean_plot <- ggplot()+
      geom_spatraster(data = mammals_pdi_shared_trait_mean,na.rm = TRUE)+
      scale_fill_viridis_c(na.value = "transparent")+
      geom_sf()+
      theme_bw()+
      ggtitle("Mammal PDi trait")+
      scale_fill_continuous_diverging(na.value = "transparent",
                                      palette="Blue-Red")

ggarrange(mammal_pd_time_plot,mammal_pdi_time_plot,
          mammal_pd_shared_trait_mean_plot,mammal_pdi_shared_trait_mean_plot,
          common.legend = FALSE)



mammal_pd_diff_plot <- ggplot()+
  geom_spatraster(data = mammals_pd_time_mean %>%
                    scale(center = FALSE)-mammals_pd_shared_trait_mean %>%
                    scale(center = FALSE),na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Mammal PD time - PD trait")+
  scale_fill_continuous_diverging(na.value = "transparent",
                                  palette="tropic")

mammal_pdi_diff_plot <- ggplot()+
  geom_spatraster(data = mammals_pdi_time_mean %>%
                    scale()-mammals_pdi_shared_trait_mean %>%
                    scale(),na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Mammal PDi time - Mammal PDi trait")+
  scale_fill_continuous_diverging(na.value = "transparent",
                                  palette="tropic")


# birds - time vs trait vs function rasters

bird_fd_plot <- ggplot()+
  geom_spatraster(data = birds_fd_shared_traits_mean %>%
                    scale(center = FALSE),na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+ggtitle("bird FD")+
  scale_fill_continuous_sequential(
    #palette="AgSunset",
    #palette="PurpleBlue",
    palette="RdPu",
    na.value = "transparent")

bird_pd_time_plot <- ggplot()+
  geom_spatraster(data = birds_pd_time_mean %>%
                    scale(center = FALSE),na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Bird PD time")+
  scale_fill_continuous_sequential(
    #palette="AgSunset",
    #palette="PurpleBlue",
    palette="RdPu",
    na.value = "transparent")

bird_pdi_time_plot <- ggplot()+
  geom_spatraster(data = birds_pdi_time_mean,
                  na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Bird PDi time")+
  scale_fill_continuous_diverging(na.value = "transparent",
                                  palette="Blue-Red")

bird_pd_shared_trait_mean_plot <- ggplot()+
  geom_spatraster(data = birds_pd_shared_trait_mean %>%
                    scale(center=FALSE),na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Bird PD trait")+
  scale_fill_continuous_sequential(
    #palette="AgSunset",
    #palette="PurpleBlue",
    palette="RdPu",
    na.value = "transparent")

bird_pdi_shared_trait_mean_plot <- ggplot()+
  geom_spatraster(data = birds_pdi_shared_trait_mean,
                  na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Bird PDi trait")+
  scale_fill_continuous_diverging(na.value = "transparent",
                                  palette="Blue-Red")

ggarrange(bird_pd_time_plot,bird_pdi_time_plot,
          bird_pd_shared_trait_mean_plot,bird_pdi_shared_trait_mean_plot)


bird_pd_diff_plot <- ggplot()+
  geom_spatraster(data = birds_pd_time_mean %>%
                    scale(center = FALSE)-birds_pd_shared_trait_mean %>%
                    scale(center = FALSE),na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Bird PD time - PD trait")+
  scale_fill_continuous_diverging(na.value = "transparent",
                                  palette="tropic")

bird_pdi_diff_plot <- ggplot()+
  geom_spatraster(data = birds_pdi_time_mean-birds_pdi_shared_trait_mean,
                  na.rm = TRUE)+
  scale_fill_viridis_c(na.value = "transparent")+
  geom_sf()+
  theme_bw()+
  ggtitle("Bird PDi time - Bird PDi trait")+
  scale_fill_continuous_diverging(na.value = "transparent",
                                  palette="tropic")


# Birds and mammals

diff_time_pd <- ggarrange(mammal_pd_diff_plot,bird_pd_diff_plot,
          common.legend = TRUE,
          legend = "right")


bm_pd_time<- ggarrange(mammal_pd_time_plot,bird_pd_time_plot,
          common.legend = TRUE,
          legend = "right",
          nrow = 1,
          ncol = 2)

bm_pd_trait <-ggarrange(mammal_pd_shared_trait_mean_plot,bird_pd_shared_trait_mean_plot,
          common.legend = TRUE,
          legend = "right",
          nrow = 1,
          ncol = 2)


pd_difference_figure <- ggarrange(bm_pd_time,
                                  bm_pd_trait,
                                  diff_time_pd,
                                  nrow = 3,
                                  ncol = 1)

ggsave(plot = pd_difference_figure,
       filename = "figures/pd_trait_vs_time_spatialv.jpg",
       width = 10,
       height = 8,
       dpi = 300,
       units = "in")

ggsave(plot = pd_difference_figure,
       filename = "figures/pd_trait_vs_time_spatialv.svg",
       width = 10,
       height = 8,
       dpi = 300,
       units = "in")


# Does it change the location of hotspots?


  mammals_shared_pd_time_top_5 <- template
  mammals_shared_pd_time_top_5[  mammals_shared%>%
                                    filter(mean_pd_time>=quantile(mammals_shared$mean_pd_time,.95))%>%
                                    pull(cell)] <- 1

  mammals_shared_pd_trait_top_5 <- template
  mammals_shared_pd_trait_top_5[  mammals_shared%>%
                                    filter(mean_pd_trait>=quantile(mammals_shared$mean_pd_trait,.95))%>%
                                    pull(cell)] <- 1

  plot(mammals_shared_pd_time_top_5)
  plot(mammals_shared_pd_trait_top_5)

  birds_shared_pd_time_top_5 <- template
  birds_shared_pd_time_top_5[  birds_shared%>%
                                   filter(mean_pd_time>=quantile(birds_shared$mean_pd_time,.95))%>%
                                   pull(cell)] <- 1

  birds_shared_pd_trait_top_5 <- template
  birds_shared_pd_trait_top_5[  birds_shared%>%
                                    filter(mean_pd_trait>=quantile(birds_shared$mean_pd_trait,.95))%>%
                                    pull(cell)] <- 1

  plot(birds_shared_pd_time_top_5)
  plot(birds_shared_pd_trait_top_5)




library(sf)
  continent_polygons <- st_read("spatial_data/countries/gadm_land_1km_buffer.gpkg")


mammal_pd_hotspots <- ggplot()+
  geom_sf(data = continent_polygons,
          fill="transparent",
          color="black")+
  geom_sf(data =
            mammals_shared_pd_time_top_5 %>%
            terra::as.polygons() %>%
            st_as_sf()%>%
            mutate(`PD Type` = 'Time')%>%
            bind_rows(mammals_shared_pd_trait_top_5 %>%
                        terra::as.polygons() %>%
                        st_as_sf()%>%
                        mutate(`PD Type` = 'Trait')),
          mapping = aes(fill=`PD Type`),
          alpha=0.5,
          color="transparent")+
  theme_bw()+
  ggtitle("Mammals")

mammal_pd_time_hotspots <- ggplot()+
  geom_sf(data = continent_polygons,
          fill="transparent",
          color="black")+
  geom_sf(data =
            mammals_shared_pd_time_top_5 %>%
            terra::as.polygons() %>%
            st_as_sf()%>%
            mutate(`PD Type` = 'Time'),
          mapping = aes(fill=`PD Type`),
          alpha=0.5,
          color="transparent")+
  theme_bw()+
  ggtitle("Mammals")




ggsave(plot = mammal_pd_hotspots,
       filename = "figures/mammal_pd_hotspots.jpg",
       width = 6,
       height = 3,
       dpi = 300,
       units = "in")

ggsave(plot = mammal_pd_hotspots,
       filename = "figures/mammal_pd_hotspots.png",
       width = 6,
       height = 3,
       dpi = 300,
       units = "in")


bird_pd_hotspots <- ggplot()+
  geom_sf(data = continent_polygons,
          fill="transparent",
          color="black")+
  geom_sf(data =
            birds_shared_pd_time_top_5 %>%
            terra::as.polygons() %>%
            st_as_sf()%>%
            mutate(`PD Type` = 'Time')%>%
            bind_rows(birds_shared_pd_trait_top_5 %>%
                        terra::as.polygons() %>%
                        st_as_sf()%>%
                        mutate(`PD Type` = 'Trait')),
          mapping = aes(fill=`PD Type`),
          alpha=0.5,
          color="transparent")+
  theme_bw()+
  ggtitle("Birds")


bird_pd_time_hotspots <- ggplot()+
  geom_sf(data = continent_polygons,
          fill="transparent",
          color="black")+
  geom_sf(data =
            birds_shared_pd_time_top_5 %>%
            terra::as.polygons() %>%
            st_as_sf()%>%
            mutate(`PD Type` = 'Time'),
          mapping = aes(fill=`PD Type`),
          alpha=0.5,
          color="transparent")+
  theme_bw()+
  ggtitle("Birds")



ggsave(plot = bird_pd_hotspots,
       filename = "figures/bird_pd_hotspots.jpg",
       width = 6,
       height = 3,
       dpi = 600,
       units = "in")

ggsave(plot = bird_pd_hotspots,
       filename = "figures/bird_pd_hotspots.png",
       width = 6,
       height = 3,
       dpi = 300,
       units = "in")


ggarrange(mammal_pd_time_hotspots,
          bird_pd_time_hotspots,
          ncol = 2,nrow = 1,
          common.legend = TRUE,
          legend = "bottom")%>%
  ggsave(plot = .,
         filename = "figures/hotspots_pd_time.jpg",
         width = 10,height = 3.5,
         units = "in",
         dpi = 300)


ggarrange(mammal_pd_hotspots,
          bird_pd_hotspots,
          ncol = 2,nrow = 1,
          common.legend = TRUE,
          legend = "bottom") %>%
  ggsave(plot = .,
         filename = "figures/hotspots_pd.jpg",
         width = 10,height = 3.5,
         units = "in",
         dpi = 300)

##########################################


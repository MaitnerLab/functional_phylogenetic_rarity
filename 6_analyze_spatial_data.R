# code to summarize/plot diversity metric rasters


#Load packages

  library(arrow)
  library(tidyverse)
  library(terra)
  library(ggplot2)

# Load template raster

  template <- rast("spatial_data/template/template.tif")
  values(template)<- NA

# shared traits  - mammals

  mammals_shared <- open_dataset("spatial_data/output/pd_and_fd_tidy/shared_traits/mammals/") %>%
    group_by(cell) %>%
    summarise(mean_pd=mean(pd),
              mean_pdi=mean(pdi),
              mean_fd = mean(fd),
              sd_pd = sd(pd),
              sd_pdi = sd(pdi),
              sd_fd = sd(fd)) %>%
    collect()

  mammals_shared_pd_mean <- template
  mammals_shared_pd_mean[mammals_shared$cell] <- mammals_shared$mean_pd

  mammals_shared_pdi_mean <- template
  mammals_shared_pdi_mean[mammals_shared$cell] <- mammals_shared$mean_pdi


  plot(mammals_shared_pd_mean)
  plot(mammals_shared_pdi_mean)

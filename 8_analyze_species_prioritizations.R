# analyze species priorities

# shared traits

  # mammals

    mammals_shared <- arrow::open_dataset("novelty_data/output/shared_traits/mammals/")



    mammal_novelty_shared <-
    mammals_shared %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect() %>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())



    cor(mammal_novelty_shared[2:9])
    cor(mammal_novelty_shared[10:13],method = "spearman")


  # birds

    birds_shared <- arrow::open_dataset("novelty_data/output/shared_traits/birds/")

    bird_novelty_shared <-
      birds_shared %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect()%>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())


    cor(bird_novelty_shared[2:9])
    cor(bird_novelty_shared[10:13],method = "spearman")


# unique traits

    # mammals

    mammals_unique <- arrow::open_dataset("novelty_data/output/unique_traits/mammals/")

    mammal_novelty_unique <-
      mammals_unique %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect()%>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())


    cor(mammal_novelty_unique[2:9])
    cor(mammal_novelty_unique[10:13],method = "spearman")


    mammal_FU_vs_ED_time <- ggplot(data = mammal_novelty_unique,
                                 mapping = aes(x=ed_time_rank,y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("Evolutionary Distrinctiveness Time Rank")+
      ylab("Functional Uniqueness Rank")+
      theme(legend.position="none")+
      ggtitle("Mammals")

    ggsave(plot = mammal_FU_vs_ED_time,
           filename = "figures/mammal_fu_vs_ed_time.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)

    mammal_FU_vs_ED_trait <- ggplot(data = mammal_novelty_unique,
                                  mapping = aes(x=ed_trait_rank,
                                                y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("Evolutionary Distrinctiveness Trait Rank")+
      ylab("Functional Uniqueness Rank")+
      theme(legend.position="none")+
      ggtitle("Mammals")

    ggsave(plot = mammal_FU_vs_ED_trait,
           filename = "figures/mammal_fu_vs_ed_trait.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)


    # birds

    birds_unique <- arrow::open_dataset("novelty_data/output/unique_traits/birds/")

    bird_novelty_unique <-
      birds_unique %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect()%>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())


    cor(bird_novelty_unique[2:9],method = "pearson")

    cor(bird_novelty_unique[10:13],method = "spearman")


    bird_FU_vs_ED_time <- ggplot(data = bird_novelty_unique,
           mapping = aes(x=ed_time_rank,y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("Evolutionary Distrinctiveness Time Rank")+
      ylab("Functional Uniqueness Rank")+
      theme(legend.position="none")+
      ggtitle("Birds")

      ggsave(plot = bird_FU_vs_ED_time,
             filename = "figures/fu_vs_ed_time.jpg",
             width = 4,height = 4,units = "in",
             dpi = 600)

    bird_FU_vs_ED_trait <- ggplot(data = bird_novelty_unique,
           mapping = aes(x=ed_trait_rank,
                         y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("Evolutionary Distrinctiveness Trait Rank")+
      ylab("Functional Uniqueness Rank")+
      theme(legend.position="none")+
      ggtitle("Birds")

    ggsave(plot = bird_FU_vs_ED_trait,
           filename = "figures/fu_vs_ed_trait.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)



################################################################################

  # Examples of species that are functionally close, but different phylogenetically

  library(arrow)
  library(tidyverse)
  library(ape)
  library(ggplot2)

   mammal_trait_dist <- readRDS("trait_data/output/shared_traits/mammals/mammals_shared_traits1.rds") %>%
     dist() %>%
     as.matrix() %>%
     as.data.frame() %>%
     rownames_to_column(var = "species") %>%
    pivot_longer(cols = 2:ncol(mammal_dist),
                 names_to = "species2",
                 values_to = "trait_dist")


   mammal_phy_dist <- readRDS("phylogenies/mammal_trees.rds")[[1]] %>%
   cophenetic.phylo() %>%
     as.matrix() %>%
     as.data.frame() %>%
     rownames_to_column(var = "species") %>%
     pivot_longer(cols = 2:ncol(mammal_dist),
                  names_to = "species2",values_to = "phy_dist")


  mammal_combined_dist <-  left_join(mammal_trait_dist,mammal_phy_dist)

  rm(mammal_phy_dist,mammal_trait_dist)

  mammal_combined_dist <- mammal_combined_dist %>%
    filter(species != species2)%>%
    mutate(trait_dist_scaled=scale(trait_dist),
           phy_dist_scaled=scale(phy_dist))%>%
    mutate(diff_distances = trait_dist_scaled-phy_dist_scaled)

  # Zaglossus_bartoni
  # Colobus_angolensis

  mammal_traits <- readRDS("trait_data/output/shared_traits/mammals/mammals_shared_traits1.rds")%>%
    as.data.frame()%>%
    rownames_to_column(var = "species")

  functional_dist_going_wrong  <-  ggplot(data = mammal_traits,
             mapping = aes(x=adult_body_mass_g,
                         litter_or_clutch_size_n))+
        geom_point()+
    geom_point(data = mammal_traits %>%
                 filter(species %in% c("Zaglossus_bartoni",
                                       "Colobus_angolensis")),color="blue",size=5)+
        ylab("log10(Litter Size)")+
        xlab("log10(Adult Body Mass g)")+
        scale_x_continuous(expand=c(0,0))+
        scale_y_continuous(expand=c(0,0))+
        theme_bw()

  ggsave(plot = functional_dist_going_wrong,
         filename = "figures/functional_dist_going_wrong.jpg",
         width = 5,
         height = 5,
         units = "in",
         dpi = 600)

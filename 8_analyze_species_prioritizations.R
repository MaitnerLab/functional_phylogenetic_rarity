# analyze species priorities

library(ggplot2)

# shared traits

  # mammals

    mammals_shared <- arrow::open_dataset("novelty_data/output/shared_traits/mammals/")

    colnames(mammals_shared)

    mammal_novelty_shared <-
    mammals_shared %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                nnd_trait_mean = mean(nnd_trait),
                nnd_time_mean = mean(nnd_time),
                mpd_trait_mean = mean(mpd_trait),
                mpd_time_mean = mean(mpd_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                nnd_trait_sd = sd(nnd_trait),
                nnd_time_sd = sd(nnd_time),
                mpd_trait_sd = sd(mpd_trait),
                mpd_time_sd = sd(mpd_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect() %>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-nnd_trait_mean) %>%
      mutate(nnd_trait_rank = row_number())%>%

      arrange(-nnd_time_mean) %>%
      mutate(nnd_time_rank = row_number())%>%

      arrange(-mpd_trait_mean) %>%
      mutate(mpd_trait_rank = row_number())%>%

      arrange(-mpd_time_mean) %>%
      mutate(mpd_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())

    cor(mammal_novelty_shared[2:9])
    cor(mammal_novelty_shared[18:25],method = "spearman")

  # birds

    birds_shared <- arrow::open_dataset("novelty_data/output/shared_traits/birds/")

    bird_novelty_shared <-
      birds_shared %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                nnd_trait_mean = mean(nnd_trait),
                nnd_time_mean = mean(nnd_time),
                mpd_trait_mean = mean(mpd_trait),
                mpd_time_mean = mean(mpd_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                nnd_trait_sd = sd(nnd_trait),
                nnd_time_sd = sd(nnd_time),
                mpd_trait_sd = sd(mpd_trait),
                mpd_time_sd = sd(mpd_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect() %>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-nnd_trait_mean) %>%
      mutate(nnd_trait_rank = row_number())%>%

      arrange(-nnd_time_mean) %>%
      mutate(nnd_time_rank = row_number())%>%

      arrange(-mpd_trait_mean) %>%
      mutate(mpd_trait_rank = row_number())%>%

      arrange(-mpd_time_mean) %>%
      mutate(mpd_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())


    cor(bird_novelty_shared[2:9])
    cor(bird_novelty_shared[18:25],method = "spearman")


# unique traits

    # mammals

    mammals_unique <- arrow::open_dataset("novelty_data/output/unique_traits/mammals/")

    mammal_novelty_unique <-
      mammals_unique %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                nnd_trait_mean = mean(nnd_trait),
                nnd_time_mean = mean(nnd_time),
                mpd_trait_mean = mean(mpd_trait),
                mpd_time_mean = mean(mpd_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                nnd_trait_sd = sd(nnd_trait),
                nnd_time_sd = sd(nnd_time),
                mpd_trait_sd = sd(mpd_trait),
                mpd_time_sd = sd(mpd_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect() %>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-nnd_trait_mean) %>%
      mutate(nnd_trait_rank = row_number())%>%

      arrange(-nnd_time_mean) %>%
      mutate(nnd_time_rank = row_number())%>%

      arrange(-mpd_trait_mean) %>%
      mutate(mpd_trait_rank = row_number())%>%

      arrange(-mpd_time_mean) %>%
      mutate(mpd_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())

  # Check out correlations
    cor(mammal_novelty_unique[2:9])

    cor(mammal_novelty_unique[18:25],
        method = "spearman")

    write.csv(x = cor(mammal_novelty_unique[2:9])%>% round(4),
              file = "tables/mammal_novelty_unique_correlations.csv",
              row.names = TRUE)

    write.csv(x =   cor(mammal_novelty_unique[18:25],
                        method = "spearman")%>% round(4),
              file = "tables/mammal_novelty_unique_correlations_ranks.csv",
              row.names = TRUE)

    write.csv(x = mammal_novelty_unique,
              file = "tables/mean_mammal_novelty.csv")

  # Check out SDs

    source("R/get_rank_variation.R")

    mammal_unique_sd <- get_rank_variation("novelty_data/output/shared_traits/mammals/")

    mammal_unique_sd %>%
      filter(!grepl(pattern = "rank",x = name)) %>%
      ggplot(mapping = aes(x= name,y=meanSD))+
      geom_bar(stat = "identity")

    mammal_unique_sd %>%
      filter(grepl(pattern = "rank",x = name)) %>%
      ggplot(mapping = aes(x= name,y=meanSD))+
      geom_bar(stat = "identity")


  # Visualize Correlations

    mammal_FU_vs_ED_time <- ggplot(data = mammal_novelty_unique,
                                 mapping = aes(x=ed_time_rank,
                                               y=fu_rank))+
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

    mammal_FU_vs_NND_trait <- ggplot(data = mammal_novelty_unique,
                                    mapping = aes(x=nnd_trait_rank,
                                                  y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("NND Trait Rank")+
      ylab("Functional Uniqueness Rank")+
      theme(legend.position="none")+
      ggtitle("Mammals")

    ggsave(plot = mammal_FU_vs_NND_trait,
           filename = "figures/mammal_fu_vs_NND_trait.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)


    mammal_FD_vs_MPD_time <- ggplot(data = mammal_novelty_unique,
                                     mapping = aes(x=mpd_time_rank,
                                                   y=fd_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("MPD Time Rank")+
      ylab("Functional Distinctiveness Rank")+
      theme(legend.position="none")+
      ggtitle("Mammals")

    ggsave(plot = mammal_FD_vs_MPD_time,
           filename = "figures/mammal_fd_vs_MPD_time.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)

    mammal_FD_vs_MPD_trait <- ggplot(data = mammal_novelty_unique,
                                    mapping = aes(x=mpd_trait_rank,
                                                  y=fd_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("MPD Trait Rank")+
      ylab("Functional Distinctiveness Rank")+
      theme(legend.position="none")+
      ggtitle("Mammals")

    ggsave(plot = mammal_FD_vs_MPD_trait,
           filename = "figures/mammal_fd_vs_MPD_trait.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)

    # birds

    birds_unique <- arrow::open_dataset("novelty_data/output/unique_traits/birds/")

    bird_novelty_unique <-
      birds_unique %>%
      group_by(species)%>%
      summarise(ed_trait_mean = mean(ed_trait),
                ed_time_mean = mean(ed_time),
                nnd_trait_mean = mean(nnd_trait),
                nnd_time_mean = mean(nnd_time),
                mpd_trait_mean = mean(mpd_trait),
                mpd_time_mean = mean(mpd_time),
                fu_mean = mean(fu),
                fd_mean = mean(fd),
                ed_trait_sd = sd(ed_trait),
                ed_time_sd = sd(ed_time),
                nnd_trait_sd = sd(nnd_trait),
                nnd_time_sd = sd(nnd_time),
                mpd_trait_sd = sd(mpd_trait),
                mpd_time_sd = sd(mpd_time),
                fu_sd = sd(fu),
                fd_sd = sd(fd))%>%
      collect() %>%
      arrange(-ed_trait_mean) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time_mean) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-nnd_trait_mean) %>%
      mutate(nnd_trait_rank = row_number())%>%

      arrange(-nnd_time_mean) %>%
      mutate(nnd_time_rank = row_number())%>%

      arrange(-mpd_trait_mean) %>%
      mutate(mpd_trait_rank = row_number())%>%

      arrange(-mpd_time_mean) %>%
      mutate(mpd_time_rank = row_number())%>%

      arrange(-fu_mean) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd_mean) %>%
      mutate(fd_rank = row_number())


    cor(bird_novelty_unique[2:9],method = "pearson")

    cor(bird_novelty_unique[10:13],method = "spearman")

    write.csv(x = cor(bird_novelty_unique[2:9]) %>% round(4),
              file = "tables/bird_novelty_unique_correlations.csv",
              row.names = TRUE)

    write.csv(x =   cor(bird_novelty_unique[18:25],
                        method = "spearman")%>% round(4),
              file = "tables/bird_novelty_unique_correlations_ranks.csv",
              row.names = TRUE)

    write.csv(x = bird_novelty_unique,
              file = "tables/mean_bird_novelty.csv")


    # Check out SDs

      source("R/get_rank_variation.R")

      bird_unique_sd <- get_rank_variation("novelty_data/output/shared_traits/birds/")

      bird_unique_sd %>%
        filter(!grepl(pattern = "rank",x = name)) %>%
        ggplot(mapping = aes(x= name,y=meanSD))+
        geom_bar(stat = "identity")

      bird_unique_sd %>%
        filter(grepl(pattern = "rank",x = name)) %>%
        ggplot(mapping = aes(x= name,y=meanSD))+
        geom_bar(stat = "identity")


  # Visualize correlations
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


    bird_FU_vs_NND_trait <- ggplot(data = bird_novelty_unique,
                                  mapping = aes(x=nnd_trait_rank,
                                                y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("NND Trait Rank")+
      ylab("Functional Uniqueness Rank")+
      theme(legend.position="none")+
      ggtitle("Birds")

    ggsave(plot = bird_FU_vs_NND_trait,
           filename = "figures/fu_vs_NND_trait.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)

    bird_FD_vs_MPD_time <- ggplot(data = bird_novelty_unique,
                                    mapping = aes(x=mpd_time_rank,
                                                  y=fd_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("MPD Time Rank")+
      ylab("Functional Distinctiveness Rank")+
      theme(legend.position="none")+
      ggtitle("Birds")

    ggsave(plot = bird_FD_vs_MPD_time,
           filename = "figures/bird_fd_vs_MPD_time.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)

    bird_FD_vs_MPD_trait <- ggplot(data = bird_novelty_unique,
                                     mapping = aes(x=mpd_trait_rank,
                                                   y=fd_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("MPD Trait Rank")+
      ylab("Functional Distinctiveness Rank")+
      theme(legend.position="none")+
      ggtitle("Birds")

    ggsave(plot = bird_FD_vs_MPD_trait,
           filename = "figures/bird_fd_vs_MPD_trait.jpg",
           width = 4,height = 4,units = "in",
           dpi = 600)

################################################################################

    # FD/FU correlations, but limited to only complete cases

      # Mammals

      mammal_novelty_unique_complete_cases <-
        mammals_unique %>%
        collect() %>%
        filter(species %in% (readRDS(file = "trait_data/unique_traits/mammals.rds")%>%
                 na.omit()%>%
                 pull(scientific_name)%>%
                 gsub(pattern = " ",replacement="_")))%>%
        group_by(species) %>%
        summarise(ed_trait_mean = mean(ed_trait),
                  ed_time_mean = mean(ed_time),
                  nnd_trait_mean = mean(nnd_trait),
                  nnd_time_mean = mean(nnd_time),
                  mpd_trait_mean = mean(mpd_trait),
                  mpd_time_mean = mean(mpd_time),
                  fu_mean = mean(fu),
                  fd_mean = mean(fd),
                  ed_trait_sd = sd(ed_trait),
                  ed_time_sd = sd(ed_time),
                  nnd_trait_sd = sd(nnd_trait),
                  nnd_time_sd = sd(nnd_time),
                  mpd_trait_sd = sd(mpd_trait),
                  mpd_time_sd = sd(mpd_time),
                  fu_sd = sd(fu),
                  fd_sd = sd(fd))%>%
        arrange(-ed_trait_mean) %>%
        mutate(ed_trait_rank = row_number())%>%

        arrange(-ed_time_mean) %>%
        mutate(ed_time_rank = row_number())%>%

        arrange(-nnd_trait_mean) %>%
        mutate(nnd_trait_rank = row_number())%>%

        arrange(-nnd_time_mean) %>%
        mutate(nnd_time_rank = row_number())%>%

        arrange(-mpd_trait_mean) %>%
        mutate(mpd_trait_rank = row_number())%>%

        arrange(-mpd_time_mean) %>%
        mutate(mpd_time_rank = row_number())%>%

        arrange(-fu_mean) %>%
        mutate(fu_rank = row_number())%>%

        arrange(-fd_mean) %>%
        mutate(fd_rank = row_number())

      # Check out correlations
      cor(mammal_novelty_unique_complete_cases[2:9])

      cor(mammal_novelty_unique_complete_cases[18:25],
          method = "spearman")

      write.csv(x = cor(mammal_novelty_unique_complete_cases[2:9])%>% round(4),
                file = "tables/mammal_novelty_unique_correlations_complete_cases.csv",
                row.names = TRUE)

      write.csv(x =   cor(mammal_novelty_unique_complete_cases[18:25],
                          method = "spearman")%>% round(4),
                file = "tables/mammal_novelty_unique_correlations_ranks_complete_cases.csv",
                row.names = TRUE)

      # Birds

      bird_novelty_unique_complete_cases <-
        birds_unique %>%
        collect() %>%
        filter(species %in% (readRDS(file = "trait_data/unique_traits/birds.rds")%>%
                               na.omit()%>%
                               pull(scientific_name)%>%
                               gsub(pattern = " ",replacement="_")))%>%
        group_by(species) %>%
        summarise(ed_trait_mean = mean(ed_trait),
                  ed_time_mean = mean(ed_time),
                  nnd_trait_mean = mean(nnd_trait),
                  nnd_time_mean = mean(nnd_time),
                  mpd_trait_mean = mean(mpd_trait),
                  mpd_time_mean = mean(mpd_time),
                  fu_mean = mean(fu),
                  fd_mean = mean(fd),
                  ed_trait_sd = sd(ed_trait),
                  ed_time_sd = sd(ed_time),
                  nnd_trait_sd = sd(nnd_trait),
                  nnd_time_sd = sd(nnd_time),
                  mpd_trait_sd = sd(mpd_trait),
                  mpd_time_sd = sd(mpd_time),
                  fu_sd = sd(fu),
                  fd_sd = sd(fd))%>%
        arrange(-ed_trait_mean) %>%
        mutate(ed_trait_rank = row_number())%>%

        arrange(-ed_time_mean) %>%
        mutate(ed_time_rank = row_number())%>%

        arrange(-nnd_trait_mean) %>%
        mutate(nnd_trait_rank = row_number())%>%

        arrange(-nnd_time_mean) %>%
        mutate(nnd_time_rank = row_number())%>%

        arrange(-mpd_trait_mean) %>%
        mutate(mpd_trait_rank = row_number())%>%

        arrange(-mpd_time_mean) %>%
        mutate(mpd_time_rank = row_number())%>%

        arrange(-fu_mean) %>%
        mutate(fu_rank = row_number())%>%

        arrange(-fd_mean) %>%
        mutate(fd_rank = row_number())

      # Check out correlations
      cor(bird_novelty_unique_complete_cases[2:9])

      cor(bird_novelty_unique_complete_cases[18:25],
          method = "spearman")

      write.csv(x = cor(bird_novelty_unique_complete_cases[2:9])%>% round(4),
                file = "tables/bird_novelty_unique_correlations_complete_cases.csv",
                row.names = TRUE)

      write.csv(x =   cor(bird_novelty_unique_complete_cases[18:25],
                          method = "spearman")%>% round(4),
                file = "tables/bird_novelty_unique_correlations_ranks_complete_cases.csv",
                row.names = TRUE)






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
    pivot_longer(cols = 2:ncol(.),
                 names_to = "species2",
                 values_to = "trait_dist")


   mammal_phy_dist <- readRDS("phylogenies/mammal_trees.rds")[[1]] %>%
   cophenetic.phylo() %>%
     as.matrix() %>%
     as.data.frame() %>%
     rownames_to_column(var = "species") %>%
     pivot_longer(cols = 2:ncol(.),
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

########################################

  # Biggest differences between trait and time scaled metrics?

  mammal_rank_diffs <-
  mammal_novelty_unique %>%
    filter(species %in% (readRDS(file = "trait_data/unique_traits/mammals.rds")%>%
                           na.omit()%>%
                           pull(scientific_name)%>%
                           gsub(pattern = " ",replacement="_")))%>%
    dplyr::select(species,ed_time_rank,ed_trait_rank) %>%
    mutate(delta_rank = ed_time_rank - ed_trait_rank)

  bird_rank_diffs <-
    bird_novelty_unique %>%
    filter(species %in% (readRDS(file = "trait_data/unique_traits/birds.rds")%>%
                           na.omit()%>%
                           pull(scientific_name)%>%
                           gsub(pattern = " ",replacement="_")))%>%
    dplyr::select(species,ed_time_rank,ed_trait_rank) %>%
    mutate(delta_rank = ed_time_rank - ed_trait_rank)

  # Euplectes_progne goes from low in time to high in traits (long tail)
  # Molothrus_oryzivorus goes from low in time to high in traits (big size)
  # Trogon_elegans goes from high in time to low in traits (generic species in a radiation)
  # Caprimulgus_manillensis goes from high in time to low in traits (generic species in a radiation)
  # Struthio_camelus is high in both
  # Opisthocomus_hoazin high in both
  # Phylloscopus_maforensis places low in both (as do many in the genus)
  # Lonchura_stygia places low in both (as do many in the genus)

  # For mammals:
    # many rodents and carnivores are higher in traits
    # some primates (e.g. Tarsius, Lepilemur) are lower in traits

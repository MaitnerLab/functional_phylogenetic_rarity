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



    ggplot(data = bird_novelty_unique,
           mapping = aes(x=ed_time_mean,y=ed_trait_mean))+
      geom_point()


    ggplot(data = mammal_novelty_unique,
           mapping = aes(x=ed_time_rank,y=fu_rank))+
      geom_point()


    ggplot(data = mammal_novelty_shared,
           mapping = aes(x=ed_trait_rank,y=fu_rank))+
      geom_point(alpha=0.5)+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)


    ggplot(data = mammal_novelty_unique,
           mapping = aes(x=ed_trait_rank,y=fu_rank))+
      geom_point(alpha=0.5)+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)


    ggplot(data = bird_novelty_shared,
           mapping = aes(x=ed_trait_rank,y=fu_rank))+
      geom_point(alpha=0.5)+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)


    ggplot(data = bird_novelty_unique,
           mapping = aes(x=ed_time_rank,y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("Evolutionary Distrinctiveness Rank")+
      ylab("Functioanl Uniqueness Rank")+
      theme(legend.position="none")

    ggplot(data = bird_novelty_unique,
           mapping = aes(x=ed_trait_rank,
                         y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)+
      scale_x_reverse(expand=c(0,0))+
      scale_y_reverse(expand=c(0,0))+
      xlab("Evolutionary Distrinctiveness Rank")+
      ylab("Functioanl Uniqueness Rank")+
      theme(legend.position="none")

    ggplot(data = bird_novelty_shared,
           mapping = aes(x=ed_trait_rank,y=fu_rank))+
      stat_density2d_filled()+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)



    ggplot(data = bird_novelty_unique,
           mapping = aes(x=ed_time_rank,y=fu_rank))+
      geom_point(alpha=0.5)+
      geom_abline(slope = 1,colour = "lightblue",linewidth = 2)


get_rank_variation <- function(parquet_folder){


  files <- list.files(parquet_folder,
                      pattern = ".gz.parquet",
                      full.names = TRUE)

  output <- NULL


  for(i in 1:length(files)){

    data_i <-
      read_parquet(files[i]) %>%
      mutate(across(where(is.numeric),scale)) %>%

    arrange(-ed_trait) %>%
      mutate(ed_trait_rank = row_number())%>%

      arrange(-ed_time) %>%
      mutate(ed_time_rank = row_number())%>%

      arrange(-nnd_trait) %>%
      mutate(nnd_trait_rank = row_number())%>%

      arrange(-nnd_time) %>%
      mutate(nnd_time_rank = row_number())%>%

      arrange(-mpd_trait) %>%
      mutate(mpd_trait_rank = row_number())%>%

      arrange(-mpd_time) %>%
      mutate(mpd_time_rank = row_number())%>%

      arrange(-fu) %>%
      mutate(fu_rank = row_number())%>%

      arrange(-fd) %>%
      mutate(fd_rank = row_number())

    output <- bind_rows(output,data_i)

  }


  output <- output %>%
    #group_by(species) %>%
    pivot_longer(cols = 2:ncol(.))%>%
    group_by(species,name) %>%
    summarise(SD = sd(value)) %>%
    group_by(name)%>%
    summarise(medianSD = median(SD),
              meanSD = mean(SD))

  return(output)

}




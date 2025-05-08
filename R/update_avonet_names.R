update_avonet_names <- function(avonet, mct_taxonomy_table){

  mct_taxonomy_lookup <- mct_taxonomy_table %>%
    select(SCI_NAME,Birdlife_name) %>%
    filter(SCI_NAME != Birdlife_name)


  max_syns <- mct_taxonomy_lookup %>%
    mutate(n_names = str_count(string = Birdlife_name,pattern = ";")+1)%>%
    arrange(-n_names)%>%
    slice_head(n = 1)%>%
    pull(n_names)

  mct_taxonomy_lookup <- mct_taxonomy_lookup %>%
    separate_wider_delim(cols = Birdlife_name,
                         delim = ";",
                         names = as.character(1:max_syns),
                         too_few = "align_start")%>%
    pivot_longer(cols = 2:(max_syns+1),
                 values_to = "bl_name")%>%
    select(-name)%>%
    na.omit()%>%
    unique()%>%
    rename(mct_name = SCI_NAME)


  for(i in 1:nrow(avonet)){

    avonet$Species1[which(avonet$Species1 == mct_taxonomy_lookup$bl_name[i])] <- mct_taxonomy_lookup$mct_name[i]

  }


  return(avonet)

}

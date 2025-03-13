#' @note
#' This portion of the code preps the needed phylogenies and trait data
#' Input data are species x cell

# Feature request for rtrees: would be nice to be able to supply an independent taxonomy.

# Load required packages

  install.packages('rtrees', repos = c(
    rtrees = 'https://daijiang.r-universe.dev',
    CRAN = 'https://cloud.r-project.org'))

library(rtrees)
library(arrow)
library(tidyverse)
library(sf)


# Prep mammal phylogenies

  mammal_tidy <- open_dataset("spatial_data/mammals/mammal_tidy/")

  mammal_species <- mammal_tidy %>%
    select(species) %>%
    unique() %>%
    collect() %>%
    pull(species)

  rm(mammal_tidy)

  mammal_maps <- st_read("spatial_data/mammals/MAMMALS.shp") %>%
    st_drop_geometry()

  sp_list <- mammal_maps %>%
    filter(sci_name %in% mammal_species) %>%
    select(species = sci_name, genus,family) %>% unique()

  sp_list <-
  sp_list %>%
    mutate(family = tolower(family))%>%
    mutate(family = tools::toTitleCase(family))

  # Manually reassign a few families to match the taxonomy used by rtrees
    # I used sp_list_df() to figure out what genus to assign these species to


  sp_list <-
    sp_list %>%
    mutate(family = case_when(genus %in% "Sicista" ~ "Dipodidae",
                              genus %in% "Miniopterus" ~ "Vespertilionidae",
                              genus %in% "Paratriaenops" ~ "Hipposideridae",
                              .default = family))



  mammal_trees <-  rtrees::get_tree(sp_list = sp_list,
                     taxon = "mammal",
                     scenario = "random_below_basal",
                     show_grafted = FALSE,
                     mc_cores = 2)

  saveRDS(object = mammal_trees,
          file = "phylogenies/mammal_trees.rds")

# Prep bird phylogenies



  bird_tidy <- open_dataset("spatial_data/birds/bird_tidy/")

  bird_species <- bird_tidy %>%
    select(species) %>%
    unique() %>%
    collect() %>%
    pull(species)

  rm(bird_tidy)


  birdlife_taxonomy_table <- read_xlsx(path = "spatial_data/birds/excel_file.xlsx",
                                       skip = 2) %>%
    filter(`Subsp. Seq.` == 0)


  bird_sp_list <- birdlife_taxonomy_table %>%
    filter(`Scientific name` %in% bird_species) %>%
    rowwise()%>%
    mutate(genus = strsplit(x = `Scientific name`,split = " ")[[1]][1])%>%
    select(species = `Scientific name`,
           genus,
           family = `Family name`) %>%
    unique()

# Manually reassign a few families to match the taxonomy used by rtrees
  # I used sp_list_df() to figure out what genus to assign these species to

  bird_sp_list <-
    bird_sp_list %>%
    mutate(family = case_when(genus %in% "Lamprolia" ~ "Rhipiduridae",
                              genus %in% "Moupinia" ~ "Sylviidae",
                              genus %in% "Lioparus" ~ "Sylviidae",
                              genus %in% "Rhopophilus" ~ "Sylviidae",
                              genus %in% "Fulvetta" ~ "Sylviidae",
                              genus %in% "Paradoxornis" ~ "Sylviidae",
                              genus %in% "Suthora" ~ "Sylviidae",
                              genus %in% "Ptiliogonys" ~ "Ptiliogonatidae",
                              genus %in% "Elachura" ~ "Elachuridae",
                              .default = family))

  bird_trees <- rtrees::get_tree(sp_list = bird_sp_list,
                                 taxon = "bird",
                                 scenario = "random_below_basal",
                                 show_grafted = FALSE,
                                 mc_cores = 2)

  saveRDS(object = bird_trees,
          file = "phylogenies/bird_trees.rds")



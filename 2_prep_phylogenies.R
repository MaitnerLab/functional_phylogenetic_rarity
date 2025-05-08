#' @note
#' This portion of the code preps the needed phylogenies
#' Input data are species x cell

# Feature request for rtrees: would be nice to be able to supply an independent taxonomy.

# Load required packages

  install.packages('rtrees', repos = c(
    rtrees = 'https://daijiang.r-universe.dev',
    CRAN = 'https://cloud.r-project.org'))

  devtools::install_github("eliotmiller/clootl")


library(rtrees)
library(arrow)
library(tidyverse)
library(sf)
library(clootl)
library(readxl)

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

  mammal_trees <- readRDS("phylogenies/mammal_trees.rds")

# Prep bird phylogenies

  bird_tidy <- open_dataset("spatial_data/birds/bird_tidy/")

  bird_species <- bird_tidy %>%
    select(species) %>%
    unique() %>%
    collect() %>%
    pull(species)

  rm(bird_tidy)

  set_avesdata_repo_path("phylogenies/mctavish_bird_trees")

  clootl::get_avesdata_repo(path = "phylogenies/mctavish_bird_trees",
                            overwrite = TRUE) #throws an error when unzipping, need to manually unzip and run the code bits in this function for now

  bird_trees <- clootl::sampleTrees(count = 100)

  mct_spp <- bird_trees[[1]]$tip.label

  length(which(!bird_species %in% gsub(pattern = "_",replacement = " ",x = mct_spp)))# only 2 species not in tree.  Current taxonomy crosswalk table doesn't include these, so leaving them out

  saveRDS(object = bird_trees,
          file = "phylogenies/bird_trees.rds")


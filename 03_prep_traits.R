#' @note
#' This portion of the code preps the needed trait data
#' Input data are species x cell

######################################################
  # Options:

    # 1) Same traits
            # Use the amniote trait database, as it contains both bird and mammal data
            # very few traits have reasonable coverage for both birds and mammals (body size and litter size)

    # 2) Different bird/mammal datasets?

        #Birds:
          # Avonet - comprehensive covere (96.6%)

        # Mammals
          # PanTHeria? - worse coverage of organismal traits than amniote traits db (and those with decent coverage are the same traits as in amniotes db)
          # Phylacine? - mass is again the only real trait covered
          # Amniote traits, but with a lower cutoff (25%)

######################################################

# Load libraries

library(tidyverse)
library(ape)
library(readxl)

############################
# Load amniote trait database

  traits <- read.csv(file = "trait_data/Amniote_trait_db/Data_Files/Amniote_Database_Aug_2015.csv",
                     na.strings = "-999") %>%
    filter(class %in% c("Aves","Mammalia")) %>%
    mutate(scientific_name = paste(genus," ",species,sep = ""))


# Get lists of needed species

  bird_tree <- readRDS("phylogenies/bird_trees.rds")

  bird_spp <- bird_tree[[1]]$tip.label

  bird_spp <- gsub(pattern = "_",
                   replacement = " ",
                   x = bird_spp)

  rm(bird_tree)

  mammal_tree <- readRDS("phylogenies/mammal_trees.rds")

  mammal_spp <- mammal_tree$MamPhy_BDvr_Completed_5911sp_topoCons_FBDasZhouEtAl_v2_tree0055.tre$tip.label

  mammal_spp <- gsub(pattern = "_",
                     replacement = " ",
                     x = mammal_spp)

  rm(mammal_tree)


# Amniote traits for both birds and mammals

  mammal_summary <-
    traits %>%
    filter(class == "Mammalia") %>%
    filter(scientific_name %in% mammal_spp) %>%
    pivot_longer(cols = 8:36,
                 names_to = "trait",
                 values_to = "value") %>%
    group_by(trait) %>%
    summarise(n_records = length(which(!is.na(value)))) %>%
    mutate(pct_complete = round((n_records/length(mammal_spp)*100),digits = 2))


  bird_summary <-
    traits %>%
    filter(class == "Aves") %>%
    filter(scientific_name %in% bird_spp) %>%
    pivot_longer(cols = 8:36,
                 names_to = "trait",
                 values_to = "value") %>%
    group_by(trait) %>%
    summarise(n_records = length(which(!is.na(value)))) %>%
    mutate(pct_complete = round((n_records/length(bird_spp)*100),digits = 2))

  amniote_coverage <-
  mammal_summary %>%
    dplyr::select(trait,mammal_pct_complete=pct_complete)%>%
    left_join(y =   bird_summary %>%
                dplyr::select(trait, bird_pct_complete=pct_complete)
              )

# only two traits have more than 40% coverage for both taxa
    shared_traits <- amniote_coverage %>%
      filter(mammal_pct_complete >= 40 & bird_pct_complete >= 40) %>%
      pull(trait)

    shared_traits #"adult_body_mass_g"       "litter_or_clutch_size_n"

    # check correlation on those

    # mammals  = weak (- 0.04)
    traits %>%
      filter(class=="Mammalia") %>%
      select(all_of(shared_traits)) %>%
      cor(use = "complete.obs")

    # birds = weak (0.08)
    traits %>%
      filter(class=="Aves") %>%
      select(all_of(shared_traits)) %>%
      cor(use = "complete.obs")


  # Make folder containing the subset of shared data

  if(!dir.exists("trait_data/shared_traits")){
    dir.create("trait_data/shared_traits",
               recursive = TRUE) }

  traits %>%
    filter(class %in% c("Aves","Mammalia")) %>%
    mutate(scientific_name = paste(genus," ",species,sep = "")) %>%
    #select(class,scientific_name,all_of(shared_traits)) %>%
    select(scientific_name,all_of(shared_traits)) %>%
    saveRDS(file = "trait_data/shared_traits/shared_traits.rds")


####################################

# Reasonable traits for mammals (25% +)

  mammal_40pct <-
  mammal_summary %>%
    filter(pct_complete > 40)%>%
    pull(trait) #only 3 traits with > 40% completeness

  c("adult_body_mass_g","adult_svl_cm","litter_or_clutch_size_n") # very similar to the shared traits.  I'll adopt a very lenient trait completion cutoff instead

  mammal_25pct <-
  mammal_summary %>%
    filter(pct_complete >= 25)%>%
    pull(trait) # 10 traits with > 25% completeness

  c("adult_body_mass_g","adult_svl_cm","birth_or_hatching_weight_g",
    "female_maturity_d","gestation_d","litter_or_clutch_size_n",
    "litters_or_clutches_per_y","longevity_y","maximum_longevity_y",
    "weaning_d" )

# Check and toss strongly correlated traits ( > 0.8)

  mammal_trait_cors <-  traits %>%
    filter(class %in% c("Mammalia")) %>%
    mutate(scientific_name = paste(genus," ",species,sep = "")) %>%
    dplyr::select(all_of(mammal_25pct)) %>%
      cor(use = "pairwise.complete.obs")

  # body mass correlated with birth weight (0.87), but body mass has better coverage
  # longevity and max longevity (.94) are correlated, long (37%), max long (37%), so tossing max longevity

  mammal_25pct <- mammal_25pct[!mammal_25pct %in% c("birth_or_hatching_weight_g","maximum_longevity_y")]

      # "adult_body_mass_g"         "adult_svl_cm"              "female_maturity_d"         "gestation_d"
      # "litter_or_clutch_size_n"   "litters_or_clutches_per_y" "longevity_y"               "weaning_d"

  mammal_summary %>%
    filter(trait %in% mammal_25pct)


  if(!dir.exists("trait_data/unique_traits")){
    dir.create("trait_data/unique_traits",
               recursive = TRUE) }


  mammal_unique <-
    traits %>%
    filter(class == "Mammalia") %>%
    mutate(scientific_name = paste(genus," ",species,sep = "")) %>%
    select(scientific_name,all_of(mammal_25pct))

  # Correct the 108 erroneous sub-year maximum longevities in Amniote (sub-annual ages misfiled as
  # longevity) before saving: independent values from AnAge/PanTHERIA where they exist, otherwise
  # set to missing for imputation, except plausible small-rodent/shrew values, which are retained.
  # A second step flags 99 values of 1 y and more that are more than threefold below the shortest
  # independent longevity among congeners (or confamilials): replaced where the species has an
  # independent value, otherwise set to missing.
  # Rules, sources and audit log: R/correct_longevity.R, trait_data/longevity_corrections_README.md,
  # tables/longevity_corrections_log.csv; described in SI Methods, "Longevity corrections".
  source("R/correct_longevity.R")
  mammal_unique <- correct_longevity(mammal_unique, amniote = traits)

  saveRDS(mammal_unique, file = "trait_data/unique_traits/mammals.rds")


############

  # Avonet

  avonet  <- read.csv("trait_data/Avonet/ELEData/TraitData/AVONET1_BirdLife.csv")

  mct_taxonomy_table <- clootl::taxonomyGet(taxonomy_year = 2023)

  # fix error in synonymy
  mct_taxonomy_table$Birdlife_name[which(mct_taxonomy_table$SCI_NAME=="Strigops habroptila")] <- "Strigops habroptilus"

  source("R/update_avonet_names.R")

  avonet <- update_avonet_names(avonet = avonet,
                      mct_taxonomy_table = mct_taxonomy_table)


  avonet_summary <-
    avonet %>%
    filter(Species1 %in% bird_spp)%>%
    select(1:21) %>%
    pivot_longer(cols = 11:21,
                 names_to = "trait",
                 values_to = "value") %>%
    group_by(trait)%>%
    summarise(n_records = length(unique(Species1))) %>%
    mutate(pct_complete = round((n_records/length(bird_spp)*100),digits = 2))


  # great complete coverage for everything I need. 93.2%, 10,271 spp

  avonet_traits <-
    avonet_summary %>% filter(pct_complete > 40) %>%
      pull(trait)

  # Check and toss strongly correlated traits ( > 0.8)

  bird_trait_cors <-  avonet %>%
    select(all_of(avonet_traits)) %>%
    cor(use = "pairwise.complete.obs")

  # toss Beak.Width (0.90 with beak depth)
  # toss Beak.Length_Nares (0.97 with beak length culmen)
  # toss Kipps.Distance (0.87 with wing length)
  # toss Secondary1 (0.92 with wing length)

  avonet_traits <- avonet_traits[!avonet_traits %in% c("Beak.Width",
                                                       "Beak.Length_Nares",
                                                       "Kipps.Distance",
                                                       "Secondary1")]

  avonet_summary %>%
    filter(trait %in% avonet_traits) #


  # One row per species. The name reconciliation above merges some AVONET taxa under one tree
  # name (362 species end up with two or more records). They are combined as the geometric mean
  # of each trait (the mean on the log10 scale, on which every analysis works), so that no script
  # has to choose a record and Rphylopars does not fit a within-species error model from them
  # (which would also shrink the single-record species toward their relatives).

  avonet %>%
    select(scientific_name = Species1, all_of(avonet_traits)) %>%
    group_by(scientific_name) %>%
    summarise(across(everything(), ~ if(all(is.na(.x))) NA_real_ else 10^mean(log10(.x), na.rm = TRUE)),
              .groups = "drop") %>%
    as.data.frame() %>%
    saveRDS(file = "trait_data/unique_traits/birds.rds")

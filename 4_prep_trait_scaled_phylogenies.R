#' @note
#' This portion of the code preps the needed trait-scaled phylogenies
#' Input data are phylogenies and traits

########################################################################

library(ape)
library(traittree)
library(tidyverse)

# Part 1: Identical traits

  source("R/rescale_multiphylo.R")

  mammal_trees <- readRDS("phylogenies/mammal_trees.rds")

  bird_trees <- readRDS("phylogenies/bird_trees.rds")

  shared_traits <- readRDS("trait_data/shared_traits/shared_traits.rds") %>%
    mutate(adult_body_mass_g = log10(adult_body_mass_g),
           litter_or_clutch_size_n = log10(litter_or_clutch_size_n))

  # rescale mammal tree

  rescale_multiphylo(multiphylo = mammal_trees,
                     traits = shared_traits,
                     output_folder = "phylogenies/output/shared_traits/mammals",
                     base_name = "mammals_shared_traits",
                     rescale_traits = TRUE,
                     output_traits_folder = "trait_data/output/shared_traits/mammals",
                     traits_base_name = "mammals_shared_traits")

  # rescale bird tree

  rescale_multiphylo(multiphylo = bird_trees,
                     traits = shared_traits,
                     output_folder = "phylogenies/output/shared_traits/birds",
                     base_name = "birds_shared_traits",
                     rescale_traits = TRUE,
                     output_traits_folder = "trait_data/output/shared_traits/birds",
                     traits_base_name = "birds_shared_traits"
                     )



# Part 2: Different traits

  # mammals

    mammal_traits <- readRDS("trait_data/unique_traits/mammals.rds") %>%
      mutate(adult_body_mass_g = log10(adult_body_mass_g),
             litter_or_clutch_size_n = log10(litter_or_clutch_size_n),
             adult_svl_cm  = log10(adult_svl_cm),
             female_maturity_d = log10(female_maturity_d),
             gestation_d = log10(gestation_d),
             litters_or_clutches_per_y = log10(litters_or_clutches_per_y),
             longevity_y = log10(longevity_y),
             weaning_d = log10(weaning_d))

    rescale_multiphylo(multiphylo = mammal_trees,
                       traits = mammal_traits,
                       output_folder = "phylogenies/output/unique_traits/mammals",
                       base_name = "mammals_unique_traits",
                       rescale_traits = TRUE,
                       output_traits_folder = "trait_data/output/unique_traits/mammals",
                       traits_base_name = "mammals_unique_traits")

  # birds

    # log-scale traits where needed

      bird_traits <- readRDS("trait_data/unique_traits/birds.rds") %>%
        mutate(Beak.Depth = log10(Beak.Depth),
               Beak.Length_Culmen = log10(Beak.Length_Culmen),
               Hand.Wing.Index = log10(Hand.Wing.Index),
               Mass = log10(Mass),
               Tail.Length = log10(Tail.Length),
               Tarsus.Length = log10(Tarsus.Length),
               Wing.Length = log10(Wing.Length))

      rescale_multiphylo(multiphylo = bird_trees,
                         traits = bird_traits,
                         output_folder = "phylogenies/output/unique_traits/birds",
                         base_name = "birds_unique_traits",
                         rescale_traits = TRUE,
                         output_traits_folder = "trait_data/output/unique_traits/birds",
                         traits_base_name = "birds_unique_traits",
                         overwrite = FALSE)





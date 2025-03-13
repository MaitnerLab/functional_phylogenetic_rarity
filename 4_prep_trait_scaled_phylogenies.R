#' @note
#' This portion of the code preps the needed trait-scaled phylogenies
#' Input data are phylogenies and traits

########################################################################

library(ape)
library(traittree)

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
                     rescale_traits = TRUE)

  # rescale bird tree

  rescale_multiphylo(multiphylo = bird_trees,
                     traits = shared_traits,
                     output_folder = "phylogenies/output/shared_traits/birds",
                     base_name = "birds_shared_traits",
                     rescale_traits = TRUE)



# Part 2: Different traits

library(FD)
library(parallel)
library(foreach)
library(doParallel)
library(ape)
library(arrow)

# Load Mazel et al fxs

source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")

# Robust convhull

source("R/robust_convhulln.R")

# Function to generate a random FD curve

source("R/random_fd_curve.R")

# Function to generate a maximum FD curve

source("R/maximum_fd_curve.R")

# function to calculate surrogacy

source("R/calc_species_level_surrogacy.R")


# mammals -----------------------------------------------------------------

#unique

mammal_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/unique/",
                               pct_iter = c(10,20,30,40,50,60,70,80,90,100),
                               ncores=2,
                               overwrite = FALSE)



pd_surrogacy_output$surrogacy_scores
#saveRDS(object = pd_surrogacy_output,file = "ms_output/surrogacy/surrogacy_output.RDS",)



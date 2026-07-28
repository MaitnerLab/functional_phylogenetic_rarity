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


# The four runs below are the taxon (mammals/birds) x trait-set (unique/shared)
# combinations. Each writes its accumulation curves under the given output_base_dir and
# returns a list with $aucs, $surrogacy_scores (per replicate), and $summary.
#
# Shared arguments:
#   pct_iter   = percentages of species retained at which the curves are evaluated
#   ncores     = worker processes for the parallel curve generation
#   n_penalty  = number of penalty pairs in the maximum-FD envelope (Mazel et al. use
#                1000). Lower it to test faster; raise it if surrogacy stays > 1.
#   overwrite  = FALSE reuses curves already on disk. Set TRUE to regenerate the
#                (now stale) max_fd curves after the envelope fix.

pct_iter  <- c(10,20,30,40,50,60,70,80,90,100)
ncores    <- 2
n_penalty <- 1000
overwrite <- FALSE


# mammals -----------------------------------------------------------------

# unique

mammal_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               overwrite = overwrite)

mammal_unique_species_pd_surrogacy_output$surrogacy_scores
mammal_unique_species_pd_surrogacy_output$summary

#saveRDS(object = mammal_unique_species_pd_surrogacy_output,
#        file = "surrogacy/mammals/unique/surrogacy_output.RDS")


# shared

mammal_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               overwrite = overwrite)

mammal_shared_species_pd_surrogacy_output$surrogacy_scores
mammal_shared_species_pd_surrogacy_output$summary

#saveRDS(object = mammal_shared_species_pd_surrogacy_output,
#        file = "surrogacy/mammals/shared/surrogacy_output.RDS")


# birds -------------------------------------------------------------------

# unique

bird_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/birds/",
                               output_base_dir = "surrogacy/birds/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               overwrite = overwrite)

bird_unique_species_pd_surrogacy_output$surrogacy_scores
bird_unique_species_pd_surrogacy_output$summary

#saveRDS(object = bird_unique_species_pd_surrogacy_output,
#        file = "surrogacy/birds/unique/surrogacy_output.RDS")


# shared

bird_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/birds/",
                               output_base_dir = "surrogacy/birds/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               overwrite = overwrite)

bird_shared_species_pd_surrogacy_output$surrogacy_scores
bird_shared_species_pd_surrogacy_output$summary

#saveRDS(object = bird_shared_species_pd_surrogacy_output,
#        file = "surrogacy/birds/shared/surrogacy_output.RDS")


# combined summary --------------------------------------------------------

# Bind the four per-run summaries into one labeled table for comparison.

combined_surrogacy_summary <-
  dplyr::bind_rows(
    cbind(taxon = "mammals", trait_set = "unique", mammal_unique_species_pd_surrogacy_output$summary),
    cbind(taxon = "mammals", trait_set = "shared", mammal_shared_species_pd_surrogacy_output$summary),
    cbind(taxon = "birds",   trait_set = "unique", bird_unique_species_pd_surrogacy_output$summary),
    cbind(taxon = "birds",   trait_set = "shared", bird_shared_species_pd_surrogacy_output$summary)
  )

combined_surrogacy_summary

#write.csv(x = combined_surrogacy_summary,
#          file = "tables/species_level_surrogacy_summary.csv",
#          row.names = FALSE)



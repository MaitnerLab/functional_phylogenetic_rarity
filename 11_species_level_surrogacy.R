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

# Function to generate a maximum FD curve (upper envelope over n_penalty penalty pairs;
# uses the optimized GreedyFD_v2 with incremental min-distance + vectorized centroid dist)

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
ncores    <- parallel::detectCores() - 1  # leave one core free
#n_penalty <- 1000 #used by Mazel
n_penalty <- 10 #for speed
overwrite <- FALSE
#overwrite <- TRUE

# n_reps caps how many replicates are processed (numerically-first iterations). Set to a
# small number (e.g. 3) with overwrite = TRUE for a quick end-to-end test; NULL = all.
# The shared-trait runs (2 traits -> 2-D hulls) are far faster than the unique-trait runs
# (8-D mammals, higher-D birds), so they are placed first for testing.
n_reps <- NULL
#n_reps <- 3 # for a quick test run

# mammals -----------------------------------------------------------------

# shared (2 traits -> fast; good for testing)

mammal_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               n_reps = n_reps,
                               overwrite = overwrite)

mammal_shared_species_pd_surrogacy_output$surrogacy_scores
mammal_shared_species_pd_surrogacy_output$summary

#saveRDS(object = mammal_shared_species_pd_surrogacy_output,
#        file = "surrogacy/mammals/shared/surrogacy_output.RDS")


# unique

mammal_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               n_reps = n_reps,
                               overwrite = overwrite)

mammal_unique_species_pd_surrogacy_output$surrogacy_scores
mammal_unique_species_pd_surrogacy_output$summary

#saveRDS(object = mammal_unique_species_pd_surrogacy_output,
#        file = "surrogacy/mammals/unique/surrogacy_output.RDS")


# birds -------------------------------------------------------------------

# shared (2 traits -> fast; good for testing)

bird_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/birds/",
                               output_base_dir = "surrogacy/birds/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               n_reps = n_reps,
                               overwrite = overwrite)

bird_shared_species_pd_surrogacy_output$surrogacy_scores
bird_shared_species_pd_surrogacy_output$summary

#saveRDS(object = bird_shared_species_pd_surrogacy_output,
#        file = "surrogacy/birds/shared/surrogacy_output.RDS")


# unique

bird_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/birds/",
                               output_base_dir = "surrogacy/birds/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty,
                               n_reps = n_reps,
                               overwrite = overwrite)

bird_unique_species_pd_surrogacy_output$surrogacy_scores
bird_unique_species_pd_surrogacy_output$summary

#saveRDS(object = bird_unique_species_pd_surrogacy_output,
#        file = "surrogacy/birds/unique/surrogacy_output.RDS")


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



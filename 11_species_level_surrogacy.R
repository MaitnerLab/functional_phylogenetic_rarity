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
#   n_penalty  = number of penalty pairs in the maximum-FD envelope. NOT hard-coded: it is
#                chosen by a tuning sweep (below) and read back in, so we use the smallest
#                value at which the FD ceiling has plateaued rather than guessing.
#   overwrite  = FALSE reuses curves already on disk. Set TRUE to regenerate the
#                max_fd curves (required whenever n_penalty changes).

pct_iter  <- c(10,20,30,40,50,60,70,80,90,100)

# ncores: number of parallel PSOCK workers. MEMORY, not cores, is the binding constraint:
# each worker holds an n x n distance/cophenetic matrix (~260 MB at ~5,700 mammal species,
# ~800 MB at ~10,000 bird species) plus a copy of the tree set. On this machine (15.5 GB
# RAM) detectCores()-1 (=13) exhausts memory and kills workers, giving
# "Error in unserialize(socklist[[n]]) : error reading from connection".
# Keep this low; use ~4 for mammals and drop to 2-3 for the (larger) bird trees.
ncores    <- 4

overwrite <- FALSE
#overwrite <- TRUE

# n_reps caps how many replicates are processed (numerically-first iterations). Set to a
# small number (e.g. 3) with overwrite = TRUE for a quick end-to-end test; NULL = all.
# The shared-trait runs (2 traits -> 2-D hulls) are far faster than the unique-trait runs
# (8-D mammals, higher-D birds), so they are placed first for testing.
n_reps <- NULL
#n_reps <- 3 # for a quick test run


# Choose n_penalty by tuning ----------------------------------------------

# Sweep a range of n_penalty on the cheap shared-trait mammal case, save the result, then
# read back the smallest n_penalty at which the maximum-FD ceiling has plateaued.
# tune_n_penalty() resumes: values already in the output file are skipped, so this is cheap
# to re-run and safely finishes an interrupted sweep. To force a fresh sweep, delete the file.

source("R/tune_n_penalty.R")

n_penalty_tuning_file <- "surrogacy/tuning/mammal_shared_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/shared_traits/mammals/",
               time_trees      = "phylogenies/mammal_trees.rds",
               trait_tree_dir  = "phylogenies/output/shared_traits/mammals/",
               tuning_base_dir = "surrogacy/tuning/mammal_shared",
               output_file     = n_penalty_tuning_file,
               pct_iter        = pct_iter,
               ncores          = ncores,
               n_reps          = 5) # a few replicates are enough to locate the plateau

# smallest n_penalty whose FD ceiling is within 1% of its plateau
n_penalty <- select_n_penalty(n_penalty_tuning_file, tol = 0.01)

message("Using n_penalty = ", n_penalty)

# Plot the sweep with the chosen n_penalty marked (dashed line + label)
n_penalty_tuning_plot <- plot_n_penalty_tuning(n_penalty_tuning_file, chosen = n_penalty)
print(n_penalty_tuning_plot)
ggplot2::ggsave(filename = "surrogacy/tuning/mammal_shared_n_penalty_tuning.jpg",
                plot = n_penalty_tuning_plot, width = 6, height = 6, dpi = 150)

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

# saveRDS(object = mammal_shared_species_pd_surrogacy_output,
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



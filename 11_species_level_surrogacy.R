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

# The unique-trait runs are heavier PER WORKER than the shared runs: on top of the same
# n x n distance/cophenetic matrix, the max-FD worker deliberately selects the extreme
# (hull-vertex) species, so its high-dimensional convhulln is much more facet- and
# memory-hungry than the random hulls. Fewer concurrent workers keeps peak memory in check
# (an OOM here shows up as "error reading from connection"). Drop to 1 if it still crashes.
ncores_unique <- 2

# Trait-space reduction for the FUNCTIONAL-diversity (convex-hull) computation of the
# unique-trait runs only. Convex-hull FRic is intractable/unstable in 8-D (facet explosion);
# following Mazel et al. (2018) we compute the hull in a reduced ordination space retaining
# this fraction of variance. Applied ONLY to the FD hull + greedy FD selection - the
# phylogeny stays raw-trait, so this is outside the Uyeda et al. (2015) critique (which is
# about fitting evolutionary models to PC axes). The shared runs (2-D) are left unreduced
# (pca_variance = NULL). For all-continuous traits this PCA == Euclidean PCoA.
pca_variance_unique <- 0.70

overwrite <- FALSE
#overwrite <- TRUE

# n_reps caps how many replicates are processed (numerically-first iterations). Set to a
# small number (e.g. 3) with overwrite = TRUE for a quick end-to-end test; NULL = all.
# The shared-trait runs (2 traits -> 2-D hulls) are far faster than the unique-trait runs
# (8-D mammals, higher-D birds), so they are placed first for testing.
n_reps <- NULL
#n_reps <- 3 # for a quick test run


# Choose n_penalty by tuning ----------------------------------------------

# The number of penalty pairs needed for the maximum-FD envelope to reach its plateau
# depends on trait dimensionality: an 8-D unique-trait hull has many more vertices than a
# 2-D shared-trait hull, so it generally needs a larger n_penalty. We therefore tune it
# TWICE - once on the cheap 2-D shared case and once on the 8-D unique case - and route
# each run to the appropriate value. Both sweeps resume (already-computed values are
# skipped); delete a tuning file to force a fresh sweep, or widen its n_penalty_vector (and
# re-run) if select_n_penalty() warns that it has not converged within the tested range.

source("R/tune_n_penalty.R")

# -- shared traits (2-D): cheap, so a wider sweep and more replicates are fine ------------

n_penalty_shared_file <- "surrogacy/tuning/mammal_shared_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/shared_traits/mammals/",
               time_trees      = "phylogenies/mammal_trees.rds",
               trait_tree_dir  = "phylogenies/output/shared_traits/mammals/",
               tuning_base_dir = "surrogacy/tuning/mammal_shared",
               output_file     = n_penalty_shared_file,
               pct_iter        = pct_iter,
               ncores          = ncores,
               n_reps          = 5,
               plateau_tol     = 0.01) # stop early once the FD ceiling plateaus

n_penalty_shared <- select_n_penalty(n_penalty_shared_file, tol = 0.01)

# -- unique traits (8-D): the 8-D convex hulls are costly, so use fewer replicates. The FD
#    ceiling is monotone in n_penalty (nested draws), so a few replicates still locate the
#    plateau cleanly. Expect the plateau at a larger n_penalty than the shared case. --------

n_penalty_unique_file <- "surrogacy/tuning/mammal_unique_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/unique_traits/mammals/",
               time_trees      = "phylogenies/mammal_trees.rds",
               trait_tree_dir  = "phylogenies/output/unique_traits/mammals/",
               tuning_base_dir = "surrogacy/tuning/mammal_unique",
               output_file     = n_penalty_unique_file,
               pct_iter        = pct_iter,
               ncores          = ncores_unique,
               n_reps          = 5,
               pca_variance    = pca_variance_unique, # tune in the SAME reduced space used for production
               plateau_tol     = 0.01) # stop early once the FD ceiling plateaus

n_penalty_unique <- select_n_penalty(n_penalty_unique_file, tol = 0.01)

message("Using n_penalty: shared = ", n_penalty_shared, ", unique = ", n_penalty_unique)

# Plot each sweep with the chosen n_penalty marked (dashed line + label)
n_penalty_shared_plot <- plot_n_penalty_tuning(n_penalty_shared_file, chosen = n_penalty_shared)
n_penalty_unique_plot <- plot_n_penalty_tuning(n_penalty_unique_file, chosen = n_penalty_unique)
print(n_penalty_shared_plot)
print(n_penalty_unique_plot)
ggplot2::ggsave("surrogacy/tuning/mammal_shared_n_penalty_tuning.jpg",
                n_penalty_shared_plot, width = 6, height = 6, dpi = 150)
ggplot2::ggsave("surrogacy/tuning/mammal_unique_n_penalty_tuning.jpg",
                n_penalty_unique_plot, width = 6, height = 6, dpi = 150)

# mammals -----------------------------------------------------------------

# shared (2 traits -> fast; good for testing)

mammal_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores,
                               n_penalty = n_penalty_shared,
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
                               ncores = ncores_unique,
                               n_penalty = n_penalty_unique,
                               n_reps = n_reps,
                               pca_variance = pca_variance_unique,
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
                               n_penalty = n_penalty_shared,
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
                               ncores = ncores_unique, # high-D AND ~10k species (~800 MB matrices); may need ncores_unique = 1
                               n_penalty = n_penalty_unique, # reuses the mammal-unique tuning (close dimensionality). Tune birds separately if desired.
                               pca_variance = pca_variance_unique,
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



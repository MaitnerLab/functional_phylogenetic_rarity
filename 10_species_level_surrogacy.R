# Species-level surrogacy: how efficiently does maximizing PD (on the time- vs. trait-scaled tree)
# capture functional diversity, following Mazel et al. (2018)? For mammals + birds x shared + unique
# traits, builds random / max-FD / max-PD(time) / max-PD(trait) convex-hull accumulation curves per
# replicate and reports surrogacy = (AUC_maxPD - AUC_random)/(AUC_maxFD - AUC_random) via
# R/calc_species_level_surrogacy.R. Writes summaries to tables/ and n_penalty tuning to surrogacy/tuning/.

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
# each worker holds an n x n distance/cophenetic matrix whose size depends on the number of
# SPECIES, not the trait dimensionality - ~260 MB at ~5,700 mammal species, ~800 MB at
# ~10,000 bird species. On this machine (15.5 GB RAM) detectCores()-1 (=13) exhausts memory
# and kills workers ("Error in unserialize(socklist[[n]]) : error reading from connection").
# The split is therefore by TAXON, not by trait set: with the unique-trait hulls now
# computed in a PCA-reduced space (see pca_variance below), shared and unique runs have the
# same per-worker footprint, so only species count (mammals vs birds) matters. Drop further
# if a run still OOMs.
ncores_mammal <- 4
ncores_bird   <- 2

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

# The number of penalty pairs the maximum-FD envelope needs to reach its plateau depends on
# the geometry of the trait space (dimensionality and species count), so n_penalty is tuned
# SEPARATELY for each taxon x trait-set combination and each run uses its own value. Sweeps
# resume (already-computed values are skipped) and stop early at the plateau; delete a tuning
# file to force a fresh sweep, or widen its n_penalty_vector (and re-run) if
# select_n_penalty() warns it has not converged. The unique-trait sweeps tune in the SAME
# PCA-reduced space used for production (pca_variance), matching the production hull.
# Mammal tuning is here; bird tuning is grouped with the bird runs below.

source("R/tune_n_penalty.R")

# === MAMMALS: n_penalty tuning ===

# shared traits (raw 2-D)
n_penalty_mammal_shared_file <- "surrogacy/tuning/mammal_shared_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/shared_traits/mammals/",
               time_trees      = "phylogenies/mammal_trees.rds",
               trait_tree_dir  = "phylogenies/output/shared_traits/mammals/",
               tuning_base_dir = "surrogacy/tuning/mammal_shared",
               output_file     = n_penalty_mammal_shared_file,
               pct_iter        = pct_iter,
               ncores          = ncores_mammal,
               n_reps          = 5,
               plateau_tol     = 0.01) # stop early once the FD ceiling plateaus

n_penalty_mammal_shared <- select_n_penalty(n_penalty_mammal_shared_file, tol = 0.01)

# unique traits (PCA-reduced; expect a larger plateau than the shared case)
n_penalty_mammal_unique_file <- "surrogacy/tuning/mammal_unique_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/unique_traits/mammals/",
               time_trees      = "phylogenies/mammal_trees.rds",
               trait_tree_dir  = "phylogenies/output/unique_traits/mammals/",
               tuning_base_dir = "surrogacy/tuning/mammal_unique",
               output_file     = n_penalty_mammal_unique_file,
               pct_iter        = pct_iter,
               ncores          = ncores_mammal,
               n_reps          = 5,
               pca_variance    = pca_variance_unique, # tune in the SAME reduced space used for production
               plateau_tol     = 0.01)

n_penalty_mammal_unique <- select_n_penalty(n_penalty_mammal_unique_file, tol = 0.01)

message("Mammal n_penalty: shared = ", n_penalty_mammal_shared,
        ", unique = ", n_penalty_mammal_unique)

# Plot each sweep with the chosen n_penalty marked (dashed line + label)
n_penalty_mammal_shared_plot <- plot_n_penalty_tuning(n_penalty_mammal_shared_file, chosen = n_penalty_mammal_shared)
n_penalty_mammal_unique_plot <- plot_n_penalty_tuning(n_penalty_mammal_unique_file, chosen = n_penalty_mammal_unique)
print(n_penalty_mammal_shared_plot)
print(n_penalty_mammal_unique_plot)
ggplot2::ggsave("surrogacy/tuning/mammal_shared_n_penalty_tuning.jpg",
                n_penalty_mammal_shared_plot, width = 6, height = 6, dpi = 150)
ggplot2::ggsave("surrogacy/tuning/mammal_unique_n_penalty_tuning.jpg",
                n_penalty_mammal_unique_plot, width = 6, height = 6, dpi = 150)

# mammals -----------------------------------------------------------------

# shared (2 traits -> fast; good for testing)

mammal_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores_mammal,
                               n_penalty = n_penalty_mammal_shared,
                               n_reps = n_reps,
                               overwrite = overwrite)

mammal_shared_species_pd_surrogacy_output$surrogacy_scores
mammal_shared_species_pd_surrogacy_output$summary

# read by 10b_species_level_surrogacy_birds.R (summary table) and R/build_fig3_surrogacy.R
saveRDS(object = mammal_shared_species_pd_surrogacy_output,
        file = "surrogacy/mammals/shared/surrogacy_output.RDS")


# unique

mammal_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/mammals/",
                               time_trees = "phylogenies/mammal_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/mammals/",
                               output_base_dir = "surrogacy/mammals/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores_mammal,
                               n_penalty = n_penalty_mammal_unique,
                               n_reps = n_reps,
                               pca_variance = pca_variance_unique,
                               overwrite = overwrite)

mammal_unique_species_pd_surrogacy_output$surrogacy_scores
mammal_unique_species_pd_surrogacy_output$summary

# read by 10b_species_level_surrogacy_birds.R (summary table) and R/build_fig3_surrogacy.R
saveRDS(object = mammal_unique_species_pd_surrogacy_output,
        file = "surrogacy/mammals/unique/surrogacy_output.RDS")


# birds -------------------------------------------------------------------

# === BIRDS: n_penalty tuning ===
# Tuned separately from mammals: birds have ~10k species (vs ~5.7k) and a different unique
# trait set, so the plateau can differ. Uses ncores_bird for the larger (~800 MB) matrices.

# shared traits (raw 2-D)
n_penalty_bird_shared_file <- "surrogacy/tuning/bird_shared_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/shared_traits/birds/",
               time_trees      = "phylogenies/bird_trees.rds",
               trait_tree_dir  = "phylogenies/output/shared_traits/birds/",
               tuning_base_dir = "surrogacy/tuning/bird_shared",
               output_file     = n_penalty_bird_shared_file,
               pct_iter        = pct_iter,
               ncores          = ncores_bird,
               n_reps          = 5,
               plateau_tol     = 0.01)

n_penalty_bird_shared <- select_n_penalty(n_penalty_bird_shared_file, tol = 0.01)

# unique traits (PCA-reduced)
n_penalty_bird_unique_file <- "surrogacy/tuning/bird_unique_n_penalty_tuning.rds"

tune_n_penalty(n_penalty_vector = c(10, 25, 50, 100, 200, 400),
               trait_dir       = "trait_data/output/unique_traits/birds/",
               time_trees      = "phylogenies/bird_trees.rds",
               trait_tree_dir  = "phylogenies/output/unique_traits/birds/",
               tuning_base_dir = "surrogacy/tuning/bird_unique",
               output_file     = n_penalty_bird_unique_file,
               pct_iter        = pct_iter,
               ncores          = ncores_bird,
               n_reps          = 5,
               pca_variance    = pca_variance_unique, # tune in the SAME reduced space used for production
               plateau_tol     = 0.01)

n_penalty_bird_unique <- select_n_penalty(n_penalty_bird_unique_file, tol = 0.01)

message("Bird n_penalty: shared = ", n_penalty_bird_shared,
        ", unique = ", n_penalty_bird_unique)

# Plot each sweep with the chosen n_penalty marked (dashed line + label)
n_penalty_bird_shared_plot <- plot_n_penalty_tuning(n_penalty_bird_shared_file, chosen = n_penalty_bird_shared)
n_penalty_bird_unique_plot <- plot_n_penalty_tuning(n_penalty_bird_unique_file, chosen = n_penalty_bird_unique)
print(n_penalty_bird_shared_plot)
print(n_penalty_bird_unique_plot)
ggplot2::ggsave("surrogacy/tuning/bird_shared_n_penalty_tuning.jpg",
                n_penalty_bird_shared_plot, width = 6, height = 6, dpi = 150)
ggplot2::ggsave("surrogacy/tuning/bird_unique_n_penalty_tuning.jpg",
                n_penalty_bird_unique_plot, width = 6, height = 6, dpi = 150)


# shared (2 traits -> fast; good for testing)

bird_shared_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/shared_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/shared_traits/birds/",
                               output_base_dir = "surrogacy/birds/shared/",
                               pct_iter = pct_iter,
                               ncores = ncores_bird,
                               n_penalty = n_penalty_bird_shared,
                               n_reps = n_reps,
                               overwrite = overwrite)

bird_shared_species_pd_surrogacy_output$surrogacy_scores
bird_shared_species_pd_surrogacy_output$summary

# saveRDS(object = bird_shared_species_pd_surrogacy_output,
#        file = "surrogacy/birds/shared/surrogacy_output.RDS")


# unique

bird_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/birds/",
                               output_base_dir = "surrogacy/birds/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores_bird, # ~10k species (~800 MB matrices); drop ncores_bird to 1 if it OOMs
                               n_penalty = n_penalty_bird_unique,
                               pca_variance = pca_variance_unique,
                               n_reps = n_reps,
                               overwrite = overwrite)

bird_unique_species_pd_surrogacy_output$surrogacy_scores
bird_unique_species_pd_surrogacy_output$summary

# saveRDS(object = bird_unique_species_pd_surrogacy_output,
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

# write.csv(x = combined_surrogacy_summary,
#          file = "tables/species_level_surrogacy_summary.csv",
#          row.names = FALSE)




# =========================================================================
# FD-COVERAGE METRICS (fric / occbin / repcov)  -- the "better metrics" analysis
# =========================================================================
# The surrogacy above uses convex-hull FRic (Mazel-comparable), which is set by the hull
# VERTICES only and so ignores interior species. calc_species_level_metric_surrogacy() repeats
# the species-level surrogacy for FRic PLUS occupied-bin richness (occbin) and functional-
# representation coverage (repcov), to show trait-scaling's advantage is not a FRic artifact.
# Unique traits are reduced to 4 PCA axes (FD literature: 3-5 dims). repcov is deferred until
# the memory-light radius-NN version is in (currently builds a full distance matrix); run
# fric+occbin now, add "repcov" after that fix.

source("R/calc_species_level_metric_surrogacy.R")

# FRic (extremes) and occbin (breadth of occupied functional strategies) both reward capturing
# DISTINCT function, which is the prioritization goal. repcov (representation of typical species)
# rewards redundancy - the opposite of prioritizing the irreplaceable - so it is left out of the
# main analysis (the code still supports metrics = c(..., "repcov") if a reviewer asks).
metric_set  <- c("fric", "occbin")
occbin_bins <- 4

run_metric_surrogacy <- function(trait_set, taxon, trait_dir, time_trees, trait_tree_dir, out_dir, axes){
  calc_species_level_metric_surrogacy(
    trait_dir = trait_dir, time_trees = time_trees, trait_tree_dir = trait_tree_dir,
    output_base_dir = out_dir, pca_axes = axes, metrics = metric_set, occbin_bins = occbin_bins,
    n_reps = n_reps, ncores = if(taxon == "mammals") ncores_mammal else ncores_bird,
    overwrite = overwrite)
}

mammal_shared_metric <- run_metric_surrogacy("shared","mammals","trait_data/output/shared_traits/mammals/",
  "phylogenies/mammal_trees.rds","phylogenies/output/shared_traits/mammals/","surrogacy_metric/mammals/shared/", NULL)
mammal_unique_metric <- run_metric_surrogacy("unique","mammals","trait_data/output/unique_traits/mammals/",
  "phylogenies/mammal_trees.rds","phylogenies/output/unique_traits/mammals/","surrogacy_metric/mammals/unique/", 4)
bird_shared_metric   <- run_metric_surrogacy("shared","birds","trait_data/output/shared_traits/birds/",
  "phylogenies/bird_trees.rds","phylogenies/output/shared_traits/birds/","surrogacy_metric/birds/shared/", NULL)
bird_unique_metric   <- run_metric_surrogacy("unique","birds","trait_data/output/unique_traits/birds/",
  "phylogenies/bird_trees.rds","phylogenies/output/unique_traits/birds/","surrogacy_metric/birds/unique/", 4)

combined_metric_surrogacy_summary <-
  dplyr::bind_rows(
    cbind(taxon = "mammals", trait_set = "shared", mammal_shared_metric$summary),
    cbind(taxon = "mammals", trait_set = "unique", mammal_unique_metric$summary),
    cbind(taxon = "birds",   trait_set = "shared", bird_shared_metric$summary),
    cbind(taxon = "birds",   trait_set = "unique", bird_unique_metric$summary)
  )

combined_metric_surrogacy_summary

# write.csv(x = combined_metric_surrogacy_summary,
#          file = "tables/species_level_metric_surrogacy_summary.csv", row.names = FALSE)

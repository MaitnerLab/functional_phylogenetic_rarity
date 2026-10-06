#' @note
#' Bird half of 10_species_level_surrogacy.R, re-run after 04c_prune_birds_to_mapped.R restricted the
#' bird trees and trait tables to the 10,048 species with range maps. Identical settings to script 10;
#' the n_penalty values tuned there (surrogacy/tuning/bird_*_n_penalty_tuning.rds) are reused rather
#' than re-tuned, because the tuning concerns the maximum-FD envelope and is insensitive to a
#' 9 percent change in species number. Outputs go to the canonical surrogacy/birds/ directories (the
#' full-tree results were moved to surrogacy/birds_full_tree/ by the chain that calls this script), so
#' R/build_fig3_surrogacy.R and 19_build_si_tables.R need no changes. Resumable: per-replicate curve
#' files already on disk are skipped.
#'
#' Usage: Rscript 10b_species_level_surrogacy_birds.R [ncores=1]
#'   ~10k species => ~800 MB distance matrices per worker; use 1 core if memory is tight.

library(FD); library(parallel); library(foreach); library(doParallel); library(ape); library(arrow)

source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")
source("R/robust_convhulln.R")
source("R/random_fd_curve.R")
source("R/maximum_fd_curve.R")
source("R/calc_species_level_surrogacy.R")
source("R/tune_n_penalty.R")

args <- commandArgs(trailingOnly = TRUE)
ncores_bird <- if(length(args) >= 1) as.integer(args[1]) else 1L

pct_iter            <- c(10, 20, 30, 40, 50, 60, 70, 80, 90, 100)
pca_variance_unique <- 0.70
overwrite           <- FALSE
n_reps              <- NULL

# guard: refuse to run on the unpruned tree
n_tips <- Ntip(readRDS("phylogenies/bird_trees.rds")[[1]])
if(n_tips > 11000) stop("phylogenies/bird_trees.rds still has ", n_tips, " tips: run 04c_prune_birds_to_mapped.R first")
cat("bird tree tips:", n_tips, "\n")

n_penalty_bird_shared <- select_n_penalty("surrogacy/tuning/bird_shared_n_penalty_tuning.rds", tol = 0.01)
n_penalty_bird_unique <- select_n_penalty("surrogacy/tuning/bird_unique_n_penalty_tuning.rds", tol = 0.01)
message("Bird n_penalty (from script 10 tuning): shared = ", n_penalty_bird_shared, ", unique = ", n_penalty_bird_unique)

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
print(bird_shared_species_pd_surrogacy_output$summary)
saveRDS(bird_shared_species_pd_surrogacy_output, "surrogacy/birds/shared/surrogacy_output.RDS")   # read by R/build_fig3_surrogacy.R

bird_unique_species_pd_surrogacy_output <-
  calc_species_level_surrogacy(trait_dir = "trait_data/output/unique_traits/birds/",
                               time_trees = "phylogenies/bird_trees.rds",
                               trait_tree_dir = "phylogenies/output/unique_traits/birds/",
                               output_base_dir = "surrogacy/birds/unique/",
                               pct_iter = pct_iter,
                               ncores = ncores_bird,
                               n_penalty = n_penalty_bird_unique,
                               pca_variance = pca_variance_unique,
                               n_reps = n_reps,
                               overwrite = overwrite)
print(bird_unique_species_pd_surrogacy_output$summary)
saveRDS(bird_unique_species_pd_surrogacy_output, "surrogacy/birds/unique/surrogacy_output.RDS")

# Combined summary (Table S1 input for 19_build_si_tables.R): mammals from their existing outputs.
rd <- function(tx, ts) readRDS(file.path("surrogacy", tx, ts, "surrogacy_output.RDS"))$summary
combined_surrogacy_summary <- dplyr::bind_rows(
  cbind(taxon = "mammals", trait_set = "unique", rd("mammals", "unique")),
  cbind(taxon = "mammals", trait_set = "shared", rd("mammals", "shared")),
  cbind(taxon = "birds",   trait_set = "unique", bird_unique_species_pd_surrogacy_output$summary),
  cbind(taxon = "birds",   trait_set = "shared", bird_shared_species_pd_surrogacy_output$summary))
print(combined_surrogacy_summary)
write.csv(combined_surrogacy_summary, "tables/species_level_surrogacy_summary.csv", row.names = FALSE)
cat("wrote tables/species_level_surrogacy_summary.csv\nDONE 10b_species_level_surrogacy_birds\n")

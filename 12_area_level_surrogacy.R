# Area-based (site-level) surrogacy - the spatial analogue of script 11.
#
# DRAFT - the pieces are drafted and unit-tested on synthetic data, but this driver has NOT
# been run end-to-end on the real data. Before a full 4-way run:
#   1) set wdpa_path to your WDPA file and confirm the IUCN class set / coverage threshold,
#   2) PROTOTYPE greedy_area_fd on one mammal replicate to time it (the per-candidate hull
#      merges are the compute risk) and set max_area_frac / pct_iter_area accordingly.
#
# Unit of selection is the 100 km grid CELL; each cell brings its whole assemblage. We
# greedily accumulate cells (complementarity) and measure FD captured vs. fraction of AREA,
# for random / max-FD / max-PD(time) / max-PD(trait) cell orders, all seeded with the same
# protected-area cells (locked in). Surrogacy = (AUC_maxPD - AUC_random)/(AUC_maxFD - AUC_random).

library(parallel)
library(foreach)
library(doParallel)
library(ape)
library(arrow)
library(Matrix)
library(geometry)
library(terra)
library(sf)

source("R/calc_area_level_surrogacy.R")
source("R/protected_area_cells.R")

# --- shared settings ------------------------------------------------------

template <- terra::rast("spatial_data/template/template.tif")

ncores_mammal <- 4                 # memory-bound; see script 11 notes
ncores_bird   <- 2
pca_variance_unique <- 0.70        # reduce unique-trait hulls (as in script 11)
pct_iter_area <- c(0.01, 0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5)
max_area_frac <- 0.5               # up to 50% of area (covers 30x30 and half-earth); revisit after prototyping
overwrite     <- FALSE
n_reps        <- NULL              # set to e.g. 1 for a quick prototype

# --- protected-area lock-in (geographic; computed once, reused for all runs) ---

# WDPA polygons from protectedplanet.net. Keep IUCN category I-II (Zupan et al. 2014); the
# manuscript also uses 1% and 10% cell-coverage thresholds - rerun with 0.01 for sensitivity.
# Run download_wdpa.R once to produce this file (automated download; git-ignored, large).
wdpa_path          <- "spatial_data/protected_areas/wdpa_IUCN_I_II.gpkg"
iucn_categories    <- c("Ia", "Ib", "II")
coverage_threshold <- 0.10

protected_cells <- protected_area_cells(wdpa_path, template,
                                        iucn_categories    = iucn_categories,
                                        coverage_threshold = coverage_threshold)$cell
# For from-scratch selection (no lock-in), set protected_cells <- NULL


# mammals =================================================================

# shared
mammal_shared_area_surrogacy <-
  calc_area_level_surrogacy(occurrence_folder = "spatial_data/mammals/mammal_tidy/",
                            time_trees        = "phylogenies/mammal_trees.rds",
                            trait_tree_dir    = "phylogenies/output/shared_traits/mammals/",
                            trait_dir         = "trait_data/output/shared_traits/mammals/",
                            output_base_dir   = "surrogacy_area/mammals/shared/",
                            protected_cells   = protected_cells,
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            ncores            = ncores_mammal,
                            n_reps            = n_reps,
                            overwrite         = overwrite)

mammal_shared_area_surrogacy$summary

# unique (PCA-reduced hull)
mammal_unique_area_surrogacy <-
  calc_area_level_surrogacy(occurrence_folder = "spatial_data/mammals/mammal_tidy/",
                            time_trees        = "phylogenies/mammal_trees.rds",
                            trait_tree_dir    = "phylogenies/output/unique_traits/mammals/",
                            trait_dir         = "trait_data/output/unique_traits/mammals/",
                            output_base_dir   = "surrogacy_area/mammals/unique/",
                            protected_cells   = protected_cells,
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            pca_variance      = pca_variance_unique,
                            ncores            = ncores_mammal,
                            n_reps            = n_reps,
                            overwrite         = overwrite)

mammal_unique_area_surrogacy$summary


# birds ===================================================================

# shared
bird_shared_area_surrogacy <-
  calc_area_level_surrogacy(occurrence_folder = "spatial_data/birds/bird_tidy/",
                            time_trees        = "phylogenies/bird_trees.rds",
                            trait_tree_dir    = "phylogenies/output/shared_traits/birds/",
                            trait_dir         = "trait_data/output/shared_traits/birds/",
                            output_base_dir   = "surrogacy_area/birds/shared/",
                            protected_cells   = protected_cells,
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            ncores            = ncores_bird,
                            n_reps            = n_reps,
                            overwrite         = overwrite)

bird_shared_area_surrogacy$summary

# unique (PCA-reduced hull)
bird_unique_area_surrogacy <-
  calc_area_level_surrogacy(occurrence_folder = "spatial_data/birds/bird_tidy/",
                            time_trees        = "phylogenies/bird_trees.rds",
                            trait_tree_dir    = "phylogenies/output/unique_traits/birds/",
                            trait_dir         = "trait_data/output/unique_traits/birds/",
                            output_base_dir   = "surrogacy_area/birds/unique/",
                            protected_cells   = protected_cells,
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            pca_variance      = pca_variance_unique,
                            ncores            = ncores_bird,
                            n_reps            = n_reps,
                            overwrite         = overwrite)

bird_unique_area_surrogacy$summary


# combined summary ========================================================

combined_area_surrogacy_summary <-
  dplyr::bind_rows(
    cbind(taxon = "mammals", trait_set = "shared", mammal_shared_area_surrogacy$summary),
    cbind(taxon = "mammals", trait_set = "unique", mammal_unique_area_surrogacy$summary),
    cbind(taxon = "birds",   trait_set = "shared", bird_shared_area_surrogacy$summary),
    cbind(taxon = "birds",   trait_set = "unique", bird_unique_area_surrogacy$summary)
  )

combined_area_surrogacy_summary

#write.csv(combined_area_surrogacy_summary,
#          file = "tables/area_level_surrogacy_summary.csv", row.names = FALSE)

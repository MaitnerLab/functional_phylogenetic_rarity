# Area-based (site-level) surrogacy - the spatial analogue of script 10.
#
# Unit of selection is the 100 km grid CELL; each cell brings its whole assemblage. We greedily
# accumulate cells FROM SCRATCH (complementarity) and measure FD captured vs. fraction of AREA,
# for random / max-FD / max-PD(time) / max-PD(trait) cell orders.
# Surrogacy = (AUC_maxPD - AUC_random)/(AUC_maxFD - AUC_random), computed per FD metric.
#
# FROM SCRATCH, NOT PA-LOCKED (2026-08-11 decision, after prototyping on real data): pre-seeding
# the ~24%-of-area protected cells makes surrogacy UNIDENTIFIABLE. Those cells hold 86% of
# species and saturate every FD metric (FRic ~100%, occbin 100%), so all cell orders share an
# identical, already-saturated locked prefix and surrogacy collapses to a trivial 1 or 0/0=NaN.
# The from-scratch curves discriminate cleanly (trait-scaling beats time-scaling for both fric
# and occbin). Existing PA protection is instead reported SEPARATELY as a descriptive baseline
# (pa_coverage_baseline(); see the "protected-area coverage baseline" section below).
#
# occbin bins are DIMENSIONALITY-SCALED so both trait sets get ~256 total boxes and are
# comparable: 16 bins/axis for the 2-trait shared runs (16^2 = 256), 4 bins/axis for the 4-axis
# unique runs (4^4 = 256). At 4 bins/axis the 2-trait grid (16 boxes) saturates instantly.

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
source("R/pa_coverage.R")

# --- shared settings ------------------------------------------------------

template <- terra::rast("spatial_data/template/template.tif")

# Per-run worker counts. Memory-bound (see script 10 notes). The UNIQUE runs build 4-D convex
# hulls per replicate and accumulate memory in the long-lived PSOCK workers, so they use FEWER
# cores than the light 2-trait SHARED runs: a first full run at 4 mammal cores OOM-killed midway
# through mammal-unique (~rep 96/100), so unique runs are throttled to 2.
ncores_mammal_shared <- 4
ncores_mammal_unique <- 2
ncores_bird_shared   <- 2
ncores_bird_unique   <- 2
# Reduce the unique traits to a FIXED number of FD-space axes. The FD literature favours 3-5
# dimensions (Maire et al. 2015; Mammola & Cardoso 2020), and at the area level FRic is very
# sensitive to dimensionality (2 axes saturates as trivially as the 2-trait shared case), so we
# use 4 axes. Shared traits are 2 raw traits (no reduction). Add sensitivity later if needed.
pca_axes_unique <- 4

# FD-coverage metrics to compute (each with its own ceiling; see R/area_fd_metrics.R):
#   fric   = convex-hull FRic (Mazel-comparable), occbin = occupied-bin richness,
#   repcov = functional-representation coverage.
# FRic (extremes) + occbin (breadth of occupied functional strategies) both reward DISTINCT
# function = the prioritization goal. repcov (representation of typical species) rewards
# redundancy, contrary to prioritizing the irreplaceable, so it is omitted from the main
# analysis (code still supports adding "repcov" if needed for a reviewer/robustness check).
area_metrics <- c("fric", "occbin")
# occbin bins-per-axis, dimensionality-scaled to ~256 total boxes so the 2-trait shared and
# 4-axis unique runs are comparable (see header). 4 bins/axis (=16 boxes) saturates the 2-trait
# grid instantly, so the shared runs use 16 bins/axis (=256 boxes).
occbin_bins_shared <- 16
occbin_bins_unique <- 4
# Area fractions at which FD is evaluated. PROTOTYPE FINDING (mammal/shared): FRic saturates
# extremely fast at the area level - a few dozen species-rich cells hold all hull-defining
# species, so all methods reach max FD by ~0.5% of area. Coarse (>=1%) breakpoints therefore
# give trivial surrogacy = 1; the discrimination lives in the sub-1% regime, so include fine
# low-area breakpoints. Above ~1% the curves are flat (still spanned for the 30x30/half-earth
# framing, but they carry no surrogacy signal).
pct_iter_area <- c(0.0002, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.25, 0.5)
max_area_frac <- 0.5               # up to 50% of area (covers 30x30 and half-earth)
overwrite     <- FALSE
n_reps        <- NULL              # set to e.g. 1 for a quick prototype

# --- protected-area cells (for the DESCRIPTIVE coverage baseline, not for lock-in) ---

# WDPA polygons from protectedplanet.net. Keep IUCN category I-II (Zupan et al. 2014); the
# manuscript also uses 1% and 10% cell-coverage thresholds - rerun with 0.01 for sensitivity.
# Run R/download_wdpa.R once to produce this file (automated download; git-ignored, large).
# These cells are used ONLY to report existing PA coverage (see below); the surrogacy runs are
# from scratch (protected_cells = NULL passed to calc_area_level_surrogacy).
wdpa_path          <- "spatial_data/protected_areas/wdpa_IUCN_I_II.gpkg"
iucn_categories    <- c("Ia", "Ib", "II")
coverage_threshold <- 0.10
baseline_reps      <- 10   # replicates to average the PA-coverage baseline over

# protected_area_cells() is slow (~4 min: rasterizes 35k polygons); cache and reuse.
pa_cache <- "spatial_data/protected_areas/protected_cells_IUCN_I_II_10pct.rds"
if(file.exists(pa_cache)){
  protected_cells <- readRDS(pa_cache)$cell
} else {
  pa_df <- protected_area_cells(wdpa_path, template,
                                iucn_categories    = iucn_categories,
                                coverage_threshold = coverage_threshold)
  saveRDS(pa_df, pa_cache)
  protected_cells <- pa_df$cell
}


# mammals =================================================================

# shared
mammal_shared_area_surrogacy <-
  calc_area_level_surrogacy(occurrence_folder = "spatial_data/mammals/mammal_tidy/",
                            time_trees        = "phylogenies/mammal_trees.rds",
                            trait_tree_dir    = "phylogenies/output/shared_traits/mammals/",
                            trait_dir         = "trait_data/output/shared_traits/mammals/",
                            output_base_dir   = "surrogacy_area/mammals/shared/",
                            protected_cells   = NULL,              # from scratch
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            metrics           = area_metrics,
                            occbin_bins       = occbin_bins_shared,
                            ncores            = ncores_mammal_shared,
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
                            protected_cells   = NULL,              # from scratch
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            pca_axes          = pca_axes_unique,
                            metrics           = area_metrics,
                            occbin_bins       = occbin_bins_unique,
                            ncores            = ncores_mammal_unique,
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
                            protected_cells   = NULL,              # from scratch
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            metrics           = area_metrics,
                            occbin_bins       = occbin_bins_shared,
                            ncores            = ncores_bird_shared,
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
                            protected_cells   = NULL,              # from scratch
                            pct_iter_area     = pct_iter_area,
                            max_area_frac     = max_area_frac,
                            pca_axes          = pca_axes_unique,
                            metrics           = area_metrics,
                            occbin_bins       = occbin_bins_unique,
                            ncores            = ncores_bird_unique,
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

write.csv(combined_area_surrogacy_summary,
          file = "tables/area_level_surrogacy_summary.csv", row.names = FALSE)


# protected-area coverage baseline ========================================
#
# Descriptive: how much diversity the CURRENT IUCN I-II network already captures at the 100 km
# scale (species / FRic / occbin / PD-time / PD-trait), averaged over baseline_reps replicates.
# This is the "how much is already protected" number; it is NOT the surrogacy denominator (the
# surrogacy runs above are from scratch). Uses the SAME occbin resolution as each run.

pa_cov <- function(taxon, trait_set, occ, ttdir, tdir, occbins, axes){
  cbind(taxon = taxon, trait_set = trait_set,
        pa_coverage_baseline(occurrence_folder = occ,
                             time_trees        = if(taxon == "mammals") "phylogenies/mammal_trees.rds"
                                                 else "phylogenies/bird_trees.rds",
                             trait_tree_dir    = ttdir,
                             trait_dir         = tdir,
                             protected_cells   = protected_cells,
                             pca_axes          = axes,
                             metrics           = area_metrics,
                             occbin_bins       = occbins,
                             baseline_reps     = baseline_reps))
}

pa_coverage_summary <-
  dplyr::bind_rows(
    pa_cov("mammals", "shared", "spatial_data/mammals/mammal_tidy/",
           "phylogenies/output/shared_traits/mammals/", "trait_data/output/shared_traits/mammals/",
           occbin_bins_shared, NULL),
    pa_cov("mammals", "unique", "spatial_data/mammals/mammal_tidy/",
           "phylogenies/output/unique_traits/mammals/", "trait_data/output/unique_traits/mammals/",
           occbin_bins_unique, pca_axes_unique),
    pa_cov("birds", "shared", "spatial_data/birds/bird_tidy/",
           "phylogenies/output/shared_traits/birds/", "trait_data/output/shared_traits/birds/",
           occbin_bins_shared, NULL),
    pa_cov("birds", "unique", "spatial_data/birds/bird_tidy/",
           "phylogenies/output/unique_traits/birds/", "trait_data/output/unique_traits/birds/",
           occbin_bins_unique, pca_axes_unique)
  )

pa_coverage_summary

write.csv(pa_coverage_summary,
          file = "tables/area_pa_coverage_baseline.csv", row.names = FALSE)

# Sensitivity of the protected-area coverage baseline (script 11, Supplementary Table S5) to the
# share of a 100 km cell that must overlap an IUCN I-II protected area for the cell to count as
# protected. The main analysis uses 10 percent; this repeats the baseline at another threshold
# (default 1 percent) with otherwise identical settings and writes
# tables/area_pa_coverage_baseline_<pct>pct.csv. Resumable: each taxon x trait-set block is saved
# to a checkpoint as it finishes and skipped on a re-run.
# Usage: Rscript R/pa_coverage_threshold_sensitivity.R [threshold, default 0.01]
suppressMessages({ library(ape); library(arrow); library(Matrix); library(geometry); library(terra); library(sf) })
source("R/calc_area_level_surrogacy.R"); source("R/protected_area_cells.R"); source("R/pa_coverage.R")

args <- commandArgs(trailingOnly = TRUE)
coverage_threshold <- if(length(args) >= 1) as.numeric(args[1]) else 0.01
tag <- sprintf("%gpct", 100 * coverage_threshold)

# settings copied from 11_area_level_surrogacy.R
template <- terra::rast("spatial_data/template/template.tif")
wdpa_path <- "spatial_data/protected_areas/wdpa_IUCN_I_II.gpkg"
iucn_categories <- c("Ia", "Ib", "II")
baseline_reps <- 10; pca_axes_unique <- 4; area_metrics <- c("fric", "occbin")
occbin_bins_shared <- 16; occbin_bins_unique <- 4

pa_cache <- sprintf("spatial_data/protected_areas/protected_cells_IUCN_I_II_%s.rds", tag)
if(file.exists(pa_cache)){ protected_cells <- readRDS(pa_cache)$cell } else {
  pa_df <- protected_area_cells(wdpa_path, template, iucn_categories = iucn_categories, coverage_threshold = coverage_threshold)
  saveRDS(pa_df, pa_cache); protected_cells <- pa_df$cell }
cat("protected cells at", tag, ":", length(protected_cells), "\n")

runs <- list(
  list("mammals", "shared", "spatial_data/mammals/mammal_tidy/", "phylogenies/output/shared_traits/mammals/", "trait_data/output/shared_traits/mammals/", occbin_bins_shared, NULL),
  list("mammals", "unique", "spatial_data/mammals/mammal_tidy/", "phylogenies/output/unique_traits/mammals/", "trait_data/output/unique_traits/mammals/", occbin_bins_unique, pca_axes_unique),
  list("birds",   "shared", "spatial_data/birds/bird_tidy/",     "phylogenies/output/shared_traits/birds/",   "trait_data/output/shared_traits/birds/",   occbin_bins_shared, NULL),
  list("birds",   "unique", "spatial_data/birds/bird_tidy/",     "phylogenies/output/unique_traits/birds/",   "trait_data/output/unique_traits/birds/",   occbin_bins_unique, pca_axes_unique))

ck_dir <- sprintf("surrogacy_area/pa_baseline_%s", tag); dir.create(ck_dir, recursive = TRUE, showWarnings = FALSE)
out <- do.call(rbind, lapply(runs, function(r){
  ck <- file.path(ck_dir, sprintf("%s_%s.rds", r[[1]], r[[2]]))
  if(file.exists(ck)) return(readRDS(ck))
  t0 <- Sys.time()
  res <- cbind(taxon = r[[1]], trait_set = r[[2]],
               pa_coverage_baseline(occurrence_folder = r[[3]],
                                    time_trees = if(r[[1]] == "mammals") "phylogenies/mammal_trees.rds" else "phylogenies/bird_trees.rds",
                                    trait_tree_dir = r[[4]], trait_dir = r[[5]], protected_cells = protected_cells,
                                    pca_axes = r[[7]], metrics = area_metrics, occbin_bins = r[[6]], baseline_reps = baseline_reps))
  saveRDS(res, ck); cat(r[[1]], r[[2]], "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"); res }))
fn <- sprintf("tables/area_pa_coverage_baseline_%s.csv", tag)
write.csv(out, fn, row.names = FALSE); cat("wrote", fn, "\n"); print(out, row.names = FALSE)

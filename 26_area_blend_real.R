# Does distance blending beat branch rescaling for AREA selection on REAL data?
#
# The simulated spatial twin (18g with blend arms) put a blended tree marginally ahead of the
# trait-scaled tree for cell selection, which is the one place a simulation disagreed with the
# manuscript's spatial claim. That claim rests on real ranges, real grids and a species-richness
# null, so it needs testing there rather than in the simulation.
#
# Mammals only, and few replicates: the blend needs a species x species matrix (about 260 MB for
# mammals, 800 MB for birds) on top of a pipeline that already OOM-killed at four cores, so this runs
# at two cores with a reduced replicate count. Birds are deliberately left out; if mammals show a
# material difference, birds become worth the memory work.
library(parallel); library(foreach); library(doParallel)
library(ape); library(arrow); library(Matrix); library(geometry); library(terra); library(sf)
source("R/calc_area_level_surrogacy.R")

pct_iter_area <- c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5)
max_area_frac <- 0.5
area_metrics  <- c("fric","occbin")
n_reps <- 10          # vs 100 in the main run; enough to separate means that differ by >0.02
blend_a <- 0.25       # the weight that performed best in the simulations

res_unique <- calc_area_level_surrogacy(
  occurrence_folder = "spatial_data/mammals/mammal_tidy/",
  time_trees        = "phylogenies/mammal_trees.rds",
  trait_tree_dir    = "phylogenies/output/unique_traits/mammals/",
  trait_dir         = "trait_data/output/unique_traits/mammals/",
  output_base_dir   = "surrogacy_area_blend/mammals/unique/",
  protected_cells   = NULL, pct_iter_area = pct_iter_area, max_area_frac = max_area_frac,
  pca_axes = 4, metrics = area_metrics, occbin_bins = 4,
  ncores = 2, n_reps = n_reps, blend_a = blend_a, overwrite = FALSE)

print(as.data.frame(res_unique$summary))
write.csv(res_unique$summary, "tables/area_blend_real_mammals_unique.csv", row.names = FALSE)
cat("DONE 26_area_blend_real\n")

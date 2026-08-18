# Endemism surrogacy (area level): does prioritising cells by endemism on the TRAIT-scaled tree
# capture FUNCTIONAL endemism better than on the TIME-scaled tree? Analogue of script 11 for
# endemism instead of FD amount. See R/endemism_surrogacy.R for the three framings reported:
#   A_hotspot   - rank cells by per-cell endemism, accumulate per-cell functional-endemism value
#                 (the standard endemism-mapping usage).
#   B_repr_PE   - complementarity: greedy max phylogenetic endemism orders, functional-endemism
#                 representation (weighted branch coverage) as the target.
#   C_repr_PD   - complementarity with the SAME max-PD orders as the main FRic/occbin analysis.
# Prototyping (mammal unique) showed trait-scaling wins for A (hotspots) but not for B/C
# (representation is dominated by species range, which is tree-independent). All three are run and
# reported honestly. From scratch (no PA lock-in), matching script 11.

library(parallel); library(foreach); library(doParallel); library(ape); library(Matrix)
source("R/endemism_surrogacy.R")

pca_axes_unique <- 4
pct_iter_area   <- c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5)
max_area_frac   <- 0.5
n_reps          <- NULL          # NULL = all 100
ncores_mammal   <- 3
ncores_bird     <- 2
overwrite       <- FALSE

run <- function(taxon, trait_set, occ, ttdir, tdir, axes, ncores){
  message(Sys.time(), "  ", taxon, " ", trait_set)
  r <- calc_area_endemism_surrogacy(
    occurrence_folder = occ,
    time_trees        = if(taxon == "mammals") "phylogenies/mammal_trees.rds" else "phylogenies/bird_trees.rds",
    trait_tree_dir    = ttdir, trait_dir = tdir,
    output_dir        = file.path("surrogacy_area_endemism", taxon, trait_set),
    pca_axes = axes, pct_iter = pct_iter_area, max_area_frac = max_area_frac,
    n_reps = n_reps, ncores = ncores, overwrite = overwrite)
  cbind(taxon = taxon, trait_set = trait_set, r$summary)
}

summ <- rbind(
  run("mammals","shared","spatial_data/mammals/mammal_tidy/",
      "phylogenies/output/shared_traits/mammals/","trait_data/output/shared_traits/mammals/", NULL, ncores_mammal),
  run("mammals","unique","spatial_data/mammals/mammal_tidy/",
      "phylogenies/output/unique_traits/mammals/","trait_data/output/unique_traits/mammals/", pca_axes_unique, ncores_mammal),
  run("birds","shared","spatial_data/birds/bird_tidy/",
      "phylogenies/output/shared_traits/birds/","trait_data/output/shared_traits/birds/", NULL, ncores_bird),
  run("birds","unique","spatial_data/birds/bird_tidy/",
      "phylogenies/output/unique_traits/birds/","trait_data/output/unique_traits/birds/", pca_axes_unique, ncores_bird)
)

print(summ)
write.csv(summ, "tables/area_endemism_surrogacy_summary.csv", row.names = FALSE)

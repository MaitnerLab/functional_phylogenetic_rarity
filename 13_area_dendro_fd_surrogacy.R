# Dendrogram-FD surrogacy (area level), with a species-RICHNESS baseline ordering, for all four
# taxon x trait-set combos. Third functional-amount metric alongside FRic/occbin (script 11), and
# the richness baseline tests whether any apparent "time wins" is really a richness effect
# (time-scaled PD is richness-correlated; dendrogram FD is terminal-branch = richness-like).
# See R/dendro_fd_surrogacy.R. From scratch (no PA lock-in), matching scripts 11/13.

library(parallel); library(foreach); library(doParallel); library(ape); library(Matrix)
source("R/dendro_fd_surrogacy.R")

pca_axes_unique <- 4
pct_iter_area   <- c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5)
max_area_frac   <- 0.5
n_reps          <- NULL
ncores_mammal   <- 3
ncores_bird     <- 2
overwrite       <- FALSE

run <- function(taxon, trait_set, occ, ttdir, tdir, axes, ncores){
  message(Sys.time(), "  ", taxon, " ", trait_set)
  cbind(taxon = taxon, trait_set = trait_set,
        calc_area_dendro_fd_surrogacy(
          occurrence_folder = occ,
          time_trees        = if(taxon == "mammals") "phylogenies/mammal_trees.rds" else "phylogenies/bird_trees.rds",
          trait_tree_dir    = ttdir, trait_dir = tdir,
          output_dir        = file.path("surrogacy_area_dendrofd", taxon, trait_set),
          pca_axes = axes, pct_iter = pct_iter_area, max_area_frac = max_area_frac,
          n_reps = n_reps, ncores = ncores, overwrite = overwrite))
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
write.csv(summ, "tables/area_dendro_fd_surrogacy_summary.csv", row.names = FALSE)

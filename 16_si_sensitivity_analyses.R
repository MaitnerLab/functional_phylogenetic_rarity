# Supplementary sensitivity analyses, saved as committed result tables:
#   (S6) occupied-bin richness surrogacy as a function of bins-per-axis (mammal shared, from scratch)
#        -> tables/occbin_bin_sensitivity.csv
#   (S7) dendrogram functional-diversity surrogacy under three clustering (linkage) methods
#        (mammal unique, from scratch), with the species-richness baseline
#        -> tables/dendro_linkage_robustness.csv
# A single representative replicate is used for each (these are resolution/robustness checks).

library(parallel); library(foreach); library(doParallel); library(ape); library(Matrix); library(geometry)
source("R/calc_area_level_surrogacy.R")
source("R/build_cbs.R"); source("R/reduce_traits_pca.R")
source("R/spatial_endemism.R"); source("R/endemism_surrogacy.R"); source("R/dendro_fd_surrogacy.R")
source("R/greedy_area_pd.R"); source("R/get_aucs.R")

pct_iter_area <- c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5)

# --- (S6) occupied-bin richness: bins-per-axis sweep (mammal shared) --------
bins_vec <- c(4, 8, 12, 16, 24)
occbin_rows <- do.call(rbind, lapply(bins_vec, function(nb){
  res <- calc_area_level_surrogacy(
    occurrence_folder = "spatial_data/mammals/mammal_tidy/",
    time_trees        = "phylogenies/mammal_trees.rds",
    trait_tree_dir    = "phylogenies/output/shared_traits/mammals/",
    trait_dir         = "trait_data/output/shared_traits/mammals/",
    output_base_dir   = file.path("surrogacy_area_sensitivity", paste0("occbin_bins", nb)),
    protected_cells = NULL, pct_iter_area = pct_iter_area, max_area_frac = 0.5,
    metrics = c("occbin"), occbin_bins = nb, ncores = 1, n_reps = 1, overwrite = TRUE)
  s <- res$summary[res$summary$metric == "occbin", ]
  data.frame(bins_per_axis = nb, total_bins = nb^2,
             surrogacy_time = s$mean_surrogacy_time, surrogacy_trait = s$mean_surrogacy_trait)
}))
write.csv(occbin_rows, "tables/occbin_bin_sensitivity.csv", row.names = FALSE)
print(occbin_rows)

# --- (S7) dendrogram functional diversity: linkage-method robustness (mammal unique) ---
trait_trees <- list.files("phylogenies/output/unique_traits/mammals/", pattern = ".tre", full.names = TRUE)
trait_files <- list.files("trait_data/output/unique_traits/mammals/",   pattern = ".rds", full.names = TRUE)
trait_trees <- trait_trees[order(readr::parse_number(basename(trait_trees)))]
trait_files <- trait_files[order(readr::parse_number(basename(trait_files)))]
it <- readr::parse_number(basename(trait_files[1]))
time_tree  <- readRDS("phylogenies/mammal_trees.rds")[[it]]
trait_tree <- read.tree(trait_trees[1])
traits <- reduce_traits_pca(readRDS(trait_files[1]), n_axes = 4)
tip_ref <- trait_tree$tip.label
cbs <- build_cbs("spatial_data/mammals/mammal_tidy/", tree_tips = tip_ref, min_coverage = 0.01)

linkage_rows <- do.call(rbind, lapply(c("average","ward.D2","complete"), function(m){
  r <- dendro_fd_surrogacy_one(cbs, time_tree, trait_tree, traits,
                               pct_iter = pct_iter_area, max_area_frac = 0.5,
                               dendro_method = m, seed = 100 + it)
  data.frame(linkage = m,
             surrogacy_time = r$surrogacy_time_for_fd,
             surrogacy_trait = r$surrogacy_trait_for_fd,
             surrogacy_richness = r$surrogacy_richness_for_fd)
}))
linkage_rows$linkage <- c("average (UPGMA)", "Ward", "complete")
write.csv(linkage_rows, "tables/dendro_linkage_robustness.csv", row.names = FALSE)
print(linkage_rows)

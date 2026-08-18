# Surrogacy simulations for the FD-COVERAGE metrics (fric / occbin / repcov).
#
# Companion to the correlation-based sims (simulate_correlations*): instead of per-species
# FU/FD correlations, this computes the ACCUMULATION surrogacy (as in scripts 11/12) on
# simulated data, for each metric, across a gradient of evolutionary rate heterogeneity
# (sigma). It reuses the same trait/tree generator (pure-birth tree rescaled to n_years, rate
# heterogeneity as a rate-as-a-trait BM process, BM traits on the rate-scaled tree, trait tree
# via traittree) and then calls metric_surrogacy_from_trees(). See simulation_theory.md for the
# generative model; sigma is the time-vs-trait wedge axis (larger sigma -> time-scaled surrogacy
# degrades while trait-scaled stays intact), so this shows whether that holds for occbin/repcov
# too, not just FRic.
#
#' @param sigma_vector Rate-heterogeneity levels (0 = clock-like BM).
#' @param max_measured Number of BM traits simulated (the FD trait pool).
#' @param n_trees,n_tips,n_years,seed Tree/trait generation controls.
#' @param metrics,pca_axes,occbin_bins,repcov_epsilon FD-coverage metric controls.
#' @return data.frame(metric, surrogacy_time, surrogacy_trait, sigma, tree).

library(phytools); library(ape); library(traittree); library(Matrix); library(geometry)
source("superseded/metric_surrogacy_from_trees.R")

simulate_metric_surrogacy <- function(sigma_vector = c(0, 0.001, 0.01, 0.1),
                                      max_measured = 10,
                                      n_trees = 10,
                                      n_tips = 100,
                                      n_years = 1000,
                                      seed = 2005,
                                      metrics = c("fric","occbin","repcov"),
                                      pca_axes = 4,
                                      occbin_bins = 4,
                                      repcov_epsilon = NULL){

  if(!is.null(seed)) set.seed(seed)
  out <- NULL

  for(sigma in sigma_vector){
    for(i in seq_len(n_trees)){
      message("sigma ", sigma, " | tree ", i, " of ", n_trees)

      # --- generate tree + rate-heterogeneous BM traits (as in simulate_correlations) ----
      tree_i <- phytools::pbtree(n = n_tips)
      tree_i$edge.length <- tree_i$edge.length * (n_years / mean(diag(ape::vcv.phylo(tree_i))))

      node_rates <- ape::rTraitCont(tree_i, model = "BM", sigma = sigma, root.value = 0.1, ancestor = TRUE)
      br <- (node_rates[tree_i$edge[, 1]] + node_rates[tree_i$edge[, 2]]) / 2
      tree_rs <- tree_i; tree_rs$edge.length <- br^2 * tree_i$edge.length

      traits <- vapply(seq_len(max_measured),
                       function(j) ape::rTraitCont(tree_rs, model = "BM", sigma = 1),
                       numeric(n_tips))
      rownames(traits) <- tree_i$tip.label
      colnames(traits) <- paste0("m", seq_len(max_measured))

      # trait-scaled tree from the full simulated trait set
      trait_tree <- traittree::scale_branches_multidimensional(
        tree = tree_i,
        traits = data.frame(species = rownames(traits), traits, check.names = FALSE))

      res <- metric_surrogacy_from_trees(tree_i, trait_tree, traits,
                                         metrics = metrics, pca_axes = pca_axes,
                                         occbin_bins = occbin_bins, repcov_epsilon = repcov_epsilon)
      res$sigma <- sigma; res$tree <- i
      out <- rbind(out, res)
    }
  }
  out
}

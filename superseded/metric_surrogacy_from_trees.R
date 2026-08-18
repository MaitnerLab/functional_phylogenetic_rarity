# In-memory, single-replicate FD-coverage-metric surrogacy from a time tree + trait tree +
# traits. This is the reusable core of calc_species_level_metric_surrogacy() (identity cbs,
# per-metric ceiling, area_metrics_curve), without any file I/O or parallelism - so it can be
# called inside the simulations (simulate_metric_surrogacy) as well as on empirical replicates.
#
#' @param time_tree,trait_tree phylo objects on the same tip set as rownames(traits).
#' @param traits Numeric matrix (rownames = species). Reduced to pca_axes for the FD space.
#' @param metrics,occbin_bins,repcov_epsilon FD-coverage metrics + parameters.
#' @param pct_iter Fractions of SPECIES at which the metrics are evaluated.
#' @return data.frame(metric, surrogacy_time, surrogacy_trait).

library(Matrix); library(geometry)
source("R/reduce_traits_pca.R"); source("R/robust_convhulln.R")
source("R/build_cbs.R"); source("R/greedy_area_pd.R")
source("R/greedy_area_coverage.R"); source("R/greedy_fric_ceiling.R")
source("R/area_fd_metrics.R"); source("R/get_aucs.R")

metric_surrogacy_from_trees <- function(time_tree, trait_tree, traits,
                                        metrics = c("fric","occbin","repcov"),
                                        pca_axes = NULL, occbin_bins = 4, repcov_epsilon = NULL,
                                        pct_iter = c(0.02,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0)){

  if(!is.null(pca_axes) && ncol(traits) > pca_axes) traits <- reduce_traits_pca(traits, n_axes = pca_axes)

  species <- rownames(traits); n <- length(species)
  cbs <- list(matrix = Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = 1,
                                            dims = c(n, n), dimnames = list(species, species)),
              species = species, cells = species, n_cells = n, n_species = n)

  ctx <- make_metric_context(traits[species, , drop = FALSE], metrics = metrics,
                             occbin_bins = occbin_bins, repcov_epsilon = repcov_epsilon)

  orders <- list(random       = sample(n),
                 max_pd_time  = greedy_area_pd(time_tree,  cbs, max_area_frac = 1)$order,
                 max_pd_trait = greedy_area_pd(trait_tree, cbs, max_area_frac = 1)$order)
  for(m in metrics){
    orders[[paste0("max_", m)]] <- if(m == "fric")
      greedy_fric_ceiling(traits[species, , drop = FALSE], cbs, max_area_frac = 1)$order
    else greedy_area_coverage(metric_incidence(m, cbs, ctx), max_area_frac = 1)$order
  }

  curves <- lapply(orders, function(o) area_metrics_curve(o, cbs, traits, ctx, pct_iter))

  out <- NULL
  for(m in metrics){
    aucs  <- vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv[[m]]), numeric(1))
    denom <- aucs[[paste0("max_", m)]] - aucs[["random"]]
    out <- rbind(out, data.frame(
      metric          = m,
      surrogacy_time  = (aucs[["max_pd_time"]]  - aucs[["random"]]) / denom,
      surrogacy_trait = (aucs[["max_pd_trait"]] - aucs[["random"]]) / denom))
  }
  out
}

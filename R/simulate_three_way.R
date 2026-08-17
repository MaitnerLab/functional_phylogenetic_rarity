# Three-way comparison for the key phase diagram. For each (sigma, n_measured) replicate, three
# spatial-prioritization TOOLS a practitioner could actually use are put on equal footing and each
# is scored by how well it captures the TRUE (full) functional space, i.e. the AUC of the metric
# accumulation curve evaluated on ALL n_total traits (measured + unmeasured):
#   (1) Time-scaled PD   : greedy max-PD on the time tree.
#   (2) Trait-scaled PD  : greedy max-PD on the tree scaled from the MEASURED traits only.
#   (3) Direct FD        : greedy on the MEASURED functional metric itself (fric / occbin / dendro-FD).
# The DIRECT-FD competitor only ever sees measured traits (honest); the full-trait greedy ceiling is
# kept separately for surrogacy scaling / reference. Winner of a cell = whichever of the three tools
# has the highest full-space AUC. See simulate_incomplete_traits.R for the generative model + helpers.

source("R/simulate_incomplete_traits.R")   # simulate_incomplete_one, .identity_cbs, and all helpers

# AUC on the FULL eval space for a named list of cell orderings, for fric, occbin and dendro-FD.
.auc_full <- function(cbs, orders, et_full, ctx_full, fd_ctx_full, pct_iter){
  curves <- lapply(orders, function(o) area_metrics_curve(o, cbs, et_full, ctx_full, pct_iter))
  list(
    fric      = vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv$fric),   numeric(1)),
    occbin    = vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv$occbin), numeric(1)),
    fd_dendro = vapply(orders, function(o){ crv <- endemism_captured_curve(o, fd_ctx_full, pct_iter, cbs$n_cells)
                                            .trapz_auc(crv$area_frac, crv$captured_frac) }, numeric(1)))
}

three_way_one <- function(n_tips = 200, n_total = 8, n_measured = 4, sigma = 0.05,
                          pca_axes = 4, occbin_bins = 4, pct_iter = seq(0.05, 1, by = 0.05), seed = NULL,
                          rate_model = "lognormal", trait_model = "BM", among_trait_rho = 1,
                          tree_gen = "yule"){
  sim <- simulate_incomplete_one(n_tips, n_total, n_measured, sigma, seed = seed,
                                 rate_model = rate_model, trait_model = trait_model,
                                 among_trait_rho = among_trait_rho, tree_gen = tree_gen)
  cbs <- .identity_cbs(rownames(sim$traits_full)); species <- cbs$species

  # full-trait functional space = the evaluation target
  et_full <- if(ncol(sim$traits_full) > pca_axes) reduce_traits_pca(sim$traits_full, n_axes = pca_axes) else sim$traits_full
  et_full <- et_full[species, , drop = FALSE]
  ctx_full    <- make_metric_context(et_full, metrics = c("fric","occbin"), occbin_bins = occbin_bins)
  fdend_full  <- functional_dendrogram(et_full)
  fd_ctx_full <- tree_branch_context(fdend_full, cbs, weight_by_range = FALSE)

  # measured-trait functional space = what the DIRECT-FD tool is allowed to see
  em <- sim$traits_measured
  et_meas <- if(ncol(em) > pca_axes) reduce_traits_pca(em, n_axes = pca_axes) else em
  et_meas <- et_meas[species, , drop = FALSE]
  ctx_meas   <- make_metric_context(et_meas, metrics = c("fric","occbin"), occbin_bins = occbin_bins)
  fdend_meas <- functional_dendrogram(et_meas)

  # shared orderings (tools 1 and 2, plus random baseline), evaluated on the full space
  base <- list(random = sample(cbs$n_cells),
               time    = greedy_area_pd(sim$time_tree,  cbs, max_area_frac = 1)$order,
               trait   = greedy_area_pd(sim$trait_tree, cbs, max_area_frac = 1)$order)
  A <- .auc_full(cbs, base, et_full, ctx_full, fd_ctx_full, pct_iter)

  # tool 3 (direct FD) orderings are metric-specific and built from MEASURED traits; score on full
  auc_full_of <- function(order, metric) if(metric == "fd_dendro"){
      crv <- endemism_captured_curve(order, fd_ctx_full, pct_iter, cbs$n_cells); .trapz_auc(crv$area_frac, crv$captured_frac)
    } else { cv <- area_metrics_curve(order, cbs, et_full, ctx_full, pct_iter); .trapz_auc(cv$area_frac, cv[[metric]]) }
  o_fd  <- list(fric      = greedy_fric_ceiling(et_meas, cbs, max_area_frac = 1)$order,
                occbin    = greedy_area_coverage(metric_incidence("occbin", cbs, ctx_meas), max_area_frac = 1)$order,
                fd_dendro = greedy_area_pd(fdend_meas, cbs, max_area_frac = 1)$order)
  # full-trait greedy ceiling (reference/surrogacy denominator), per metric
  o_ceil <- list(fric      = greedy_fric_ceiling(et_full, cbs, max_area_frac = 1)$order,
                 occbin    = greedy_area_coverage(metric_incidence("occbin", cbs, ctx_full), max_area_frac = 1)$order,
                 fd_dendro = greedy_area_pd(fdend_full, cbs, max_area_frac = 1)$order)

  do.call(rbind, lapply(c("fric","occbin","fd_dendro"), function(mt){
    data.frame(metric = mt, sigma = sigma, n_measured = n_measured, n_total = n_total,
               frac_measured = n_measured / n_total, rate_cv = sim$rate_cv, rate_sd = sim$rate_sd,
               auc_random = A[[mt]][["random"]],
               auc_time   = A[[mt]][["time"]],
               auc_trait  = A[[mt]][["trait"]],
               auc_fd     = auc_full_of(o_fd[[mt]],   mt),
               auc_ceil   = auc_full_of(o_ceil[[mt]], mt))
  }))
}

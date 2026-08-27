# Area-level version of the three-way phase-diagram simulation (Fig 2 -> its spatial SI companion).
#
# The species-level three-way sim (simulate_three_way.R) treats every species as its own unit
# (.identity_cbs). Here we instead give each simulated species a GEOGRAPHIC RANGE on a grid and
# put the three tools to work selecting GRID CELLS, exactly as a real spatial prioritization would.
# The point of doing this in simulation (rather than with the empirical area analysis) is that here
# we know the TRUE, complete trait space, so each tool is scored against all traits, measured AND
# unmeasured, which the real-data area figure cannot do. Everything downstream of the cell-by-species
# matrix (greedy PD/coverage, accumulation curves, AUC) is reused unchanged from the species-level
# pipeline; only the cbs changes from identity to ranged.

source("R/simulate_three_way.R")   # .auc_full, three_way_one, and (via it) simulate_incomplete_one + helpers

# Ranged cell-by-species matrix: G x G grid, each species gets a contiguous range grown by flood
# fill from a seed cell to a heavy-tailed target size (many small ranges, few wide), so range-
# restrictedness varies as in real assemblages. If `centroids` (n x 2 in [0,1]) are supplied the
# seed cell is that species' centroid, so phylogenetically structured centroids (relatives near each
# other) yield spatially covarying assemblages; otherwise the seed is random (independent ranges).
# Same sparse cells x species format as build_cbs(), so cbs_cell_species() and the greedies work
# unchanged. Empty cells are dropped.
.ranged_cbs <- function(species, grid = 16L, range_frac_mean = 0.05, centroids = NULL, seed = NULL){
  if(!is.null(seed)) set.seed(seed)
  G <- as.integer(grid); ncell <- G * G; n <- length(species)
  cid <- function(r, c) (c - 1L) * G + r
  I <- integer(0); J <- integer(0)
  for(s in seq_len(n)){
    target <- max(1L, min(ncell, as.integer(ceiling(stats::rexp(1, rate = 1 / (range_frac_mean * ncell))))))
    start  <- if(is.null(centroids)) sample.int(ncell, 1L) else
      cid(min(G, max(1L, as.integer(round(centroids[s, 1] * (G - 1))) + 1L)),
          min(G, max(1L, as.integer(round(centroids[s, 2] * (G - 1))) + 1L)))
    taken  <- logical(ncell); taken[start] <- TRUE
    occ <- start; frontier <- start
    while(length(occ) < target && length(frontier)){
      fc <- frontier[sample.int(length(frontier), 1L)]
      r  <- ((fc - 1L) %% G) + 1L; cc <- ((fc - 1L) %/% G) + 1L
      nb <- integer(0)
      if(r > 1L) nb <- c(nb, cid(r - 1L, cc)); if(r < G) nb <- c(nb, cid(r + 1L, cc))
      if(cc > 1L) nb <- c(nb, cid(r, cc - 1L)); if(cc < G) nb <- c(nb, cid(r, cc + 1L))
      nb <- nb[!taken[nb]]
      if(length(nb)){ pick <- nb[sample.int(length(nb), 1L)]; taken[pick] <- TRUE
        occ <- c(occ, pick); frontier <- c(frontier, pick)
      } else frontier <- frontier[frontier != fc]
    }
    I <- c(I, occ); J <- c(J, rep.int(s, length(occ)))
  }
  used  <- sort(unique(I)); remap <- match(I, used)
  M <- Matrix::sparseMatrix(i = remap, j = J, x = 1, dims = c(length(used), n),
                            dimnames = list(paste0("cell", used), species))
  list(matrix = M, species = species, cells = rownames(M), n_cells = nrow(M), n_species = n)
}

# One area-level replicate: identical to three_way_one() but selecting cells over simulated ranges.
three_way_area_one <- function(n_tips = 200, n_total = 32, n_measured = 16, sigma = 0.05,
                               include_blend = FALSE,
                               a_grid = seq(0, 1, by = 0.125), max_folds = 6L,
                               pca_axes = 4, occbin_bins = 4, pct_iter = seq(0.05, 1, by = 0.05),
                               seed = NULL, rate_model = "lognormal", trait_model = "BM",
                               grid = 16L, range_frac_mean = 0.05, phylo_spatial = TRUE){
  sim <- simulate_incomplete_one(n_tips, n_total, n_measured, sigma, seed = seed,
                                 rate_model = rate_model, trait_model = trait_model)
  # geographic centroids with phylogenetic signal (relatives cluster in space), independent of the
  # functional traits: two Brownian coordinates on the time tree, rank-spread to fill the grid evenly.
  cen <- NULL
  if(phylo_spatial){
    if(!is.null(seed)) set.seed(seed + 700000L)
    xy <- cbind(ape::rTraitCont(sim$time_tree, model = "BM", sigma = 1),
                ape::rTraitCont(sim$time_tree, model = "BM", sigma = 1))[rownames(sim$traits_full), , drop = FALSE]
    cen <- apply(xy, 2, function(v) (rank(v, ties.method = "average") - 0.5) / length(v))
  }
  cbs <- .ranged_cbs(rownames(sim$traits_full), grid = grid, range_frac_mean = range_frac_mean,
                     centroids = cen, seed = if(is.null(seed)) NULL else seed + 500000L)
  species <- cbs$species

  # full-trait functional space = the evaluation target (all traits, measured + unmeasured)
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

  # shared cell orderings scored on the full space: random baseline, time-scaled PD, trait-scaled PD,
  # and a strict species-richness selection (greedy max species coverage), the baseline that exposes
  # the richness confound on representation-type metrics in the empirical area analysis.
  base <- list(random   = sample(cbs$n_cells),
               time     = greedy_area_pd(sim$time_tree,  cbs, max_area_frac = 1)$order,
               trait    = greedy_area_pd(sim$trait_tree, cbs, max_area_frac = 1)$order,
               richness = greedy_area_coverage(cbs$matrix, max_area_frac = 1)$order)
  A_CV <- list()
  if(include_blend){
    # the other route to combining: blend the pairwise distance matrices, then UPGMA so the result
    # can drive the same greedy cell selection as every other arm
    nm <- function(m) m / max(m)
    spp     <- cbs$species
    D_tr    <- nm(as.matrix(stats::dist(et_meas[spp, , drop = FALSE])))
    D_time  <- nm(cophenetic.phylo(sim$time_tree))[spp, spp]
    D_trait <- nm(cophenetic.phylo(sim$trait_tree))[spp, spp]
    upgma_order <- function(D) greedy_area_pd(
      ape::as.phylo(stats::hclust(stats::as.dist(D), method = "average")), cbs, max_area_frac = 1)$order
    base$blend_time_a25  <- upgma_order(0.25 * D_time  + 0.75 * D_tr)
    base$blend_trait_a25 <- upgma_order(0.25 * D_trait + 0.75 * D_tr)
    # Both blends also get a weight chosen by CROSS-VALIDATION within the measured traits, the rule a
    # practitioner can actually apply and the one the species-level analysis uses. Comparing the two
    # phylogenetic components at one common fixed weight confounds the choice of component with the
    # choice of weight, because the dated and the rescaled component do not prefer the same weight.
    # Criterion is the distance-structure ("Mantel-style") one: hold out each measured trait, rebuild
    # the trait distances from the rest, and take the weight whose blended matrix best reproduces the
    # held-out trait's own distances over all pairs.
    meas <- sim$traits_measured[spp, , drop = FALSE]
    k    <- ncol(meas)
    lt   <- lower.tri(D_time)
    tune_a <- function(D_phy){
      if(k < 2) return(NA_real_)
      folds <- if(k <= max_folds) seq_len(k) else sample.int(k, max_folds)
      cvmat <- vapply(folds, function(j){
        D_rest <- nm(as.matrix(stats::dist(meas[, -j, drop = FALSE])))
        Hv     <- nm(as.matrix(stats::dist(meas[,  j, drop = FALSE])))[lt]
        vapply(a_grid, function(a) cor((a * D_phy + (1 - a) * D_rest)[lt], Hv), numeric(1))
      }, numeric(length(a_grid)))
      a_grid[which.max(rowMeans(cvmat, na.rm = TRUE))]
    }
    for(nm_c in c("time", "trait")){
      D_phy <- if(nm_c == "time") D_time else D_trait
      a_cv  <- tune_a(D_phy)
      A_CV[[nm_c]] <- a_cv
      if(!is.na(a_cv))
        base[[paste0("blend_cv_", nm_c)]] <- upgma_order(a_cv * D_phy + (1 - a_cv) * D_tr)
    }
  }
  A <- .auc_full(cbs, base, et_full, ctx_full, fd_ctx_full, pct_iter)

  auc_full_of <- function(order, metric) if(metric == "fd_dendro"){
      crv <- endemism_captured_curve(order, fd_ctx_full, pct_iter, cbs$n_cells); .trapz_auc(crv$area_frac, crv$captured_frac)
    } else { cv <- area_metrics_curve(order, cbs, et_full, ctx_full, pct_iter); .trapz_auc(cv$area_frac, cv[[metric]]) }
  # tool 3 (direct FD): cell orders built from MEASURED traits, scored on the full space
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
               n_cells = cbs$n_cells,
               auc_random = A[[mt]][["random"]],
               auc_time   = A[[mt]][["time"]],
               auc_trait  = A[[mt]][["trait"]],
               auc_blend_time  = if(include_blend) A[[mt]][["blend_time_a25"]]  else NA_real_,
               auc_blend_trait = if(include_blend) A[[mt]][["blend_trait_a25"]] else NA_real_,
               a_cv_time  = if(is.null(A_CV$time))  NA_real_ else A_CV$time,
               a_cv_trait = if(is.null(A_CV$trait)) NA_real_ else A_CV$trait,
               auc_blend_cv_time  = if(!is.null(A[[mt]][["blend_cv_time"]]))  A[[mt]][["blend_cv_time"]]  else NA_real_,
               auc_blend_cv_trait = if(!is.null(A[[mt]][["blend_cv_trait"]])) A[[mt]][["blend_cv_trait"]] else NA_real_,
               auc_rich   = A[[mt]][["richness"]],
               auc_fd     = auc_full_of(o_fd[[mt]],   mt),
               auc_ceil   = auc_full_of(o_ceil[[mt]], mt))
  }))
}

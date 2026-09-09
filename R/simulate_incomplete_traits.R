# Simulations with INCOMPLETE trait data: does trait-scaling's advantage hold when the tree is
# scaled from only the MEASURED traits but functional diversity is evaluated on the TRUE (full)
# trait space? On real data we can only evaluate against measured traits, which understates
# trait-scaling (its premise, after Owen et al. 2019, is that branch lengths proxy ALL evolved
# features, measured + unmeasured). Here we know the full trait space, so we can test the fair case.
#
# Generative model (as in simulate_metric_surrogacy): pure-birth tree rescaled to n_years; rate
# heterogeneity as a rate-as-a-trait BM (sigma); n_total BM traits on the rate-scaled tree. The
# trait tree is scaled from the first n_measured traits only. Surrogacy of max-PD(time) and
# max-PD(trait, measured) is then evaluated for FRic, occbin (extent) and dendrogram FD
# (representation), against BOTH the measured-only space and the full space.

library(phytools); library(ape); library(traittree); library(Matrix); library(geometry)
source("R/reduce_traits_pca.R"); source("R/robust_convhulln.R")
source("R/greedy_area_pd.R"); source("R/greedy_area_coverage.R"); source("R/greedy_fric_ceiling.R")
source("R/area_fd_metrics.R"); source("R/get_aucs.R")
source("R/spatial_endemism.R"); source("R/endemism_surrogacy.R")  # functional_dendrogram, tree_branch_context, endemism_captured_curve
source("R/collapse_resolution.R")   # collapse_to_resolution (phylogenetic-resolution SI figure)

.identity_cbs <- function(species){
  n <- length(species)
  list(matrix = Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = 1,
                                     dims = c(n, n), dimnames = list(species, species)),
       species = species, cells = species, n_cells = n, n_species = n)
}

#' One replicate: tree + rate-heterogeneous traits, measured subset, trait tree from measured.
simulate_incomplete_one <- function(n_tips = 200, n_total = 8, n_measured = 4,
                                    sigma = 0.05, n_years = 1000, seed = NULL,
                                    rate_model = c("lognormal", "bm_rate_trait"),
                                    trait_model = c("BM", "OU", "EB", "two_rate"),
                                    among_trait_rho = 1, trait_cor = 0,
                                    tree_gen = c("yule", "birth_death", "high_turnover", "coalescent"),
                                    phylo_resolution = 1){
  rate_model <- match.arg(rate_model)
  trait_model <- match.arg(trait_model)
  tree_gen <- match.arg(tree_gen)
  if(!is.null(seed)) set.seed(seed)
  # Phylogeny-generating model (Supplementary Fig. for tree-model robustness). All are rescaled to a
  # common root age below, so they differ only in SHAPE (node-depth and branch-length distribution):
  # yule = pure birth (default, = every existing simulation); birth_death / high_turnover add extinction
  # (mu/lambda = 0.5 and 0.9, the "pull of the present"); coalescent = very tippy (rcoal). yule keeps
  # the exact original call so Fig 2, S1-S4 are unchanged.
  tree <- switch(tree_gen,
    yule          = phytools::pbtree(n = n_tips),
    birth_death   = ape::rphylo(n = n_tips, birth = 1, death = 0.5),
    high_turnover = ape::rphylo(n = n_tips, birth = 1, death = 0.9),
    coalescent    = ape::rcoal(n_tips))
  tree$edge.length <- tree$edge.length * (n_years / mean(diag(ape::vcv.phylo(tree))))

  # Among-trait rate variation (Supplementary Fig. S2). By default (among_trait_rho = 1) ALL traits
  # on a branch share one per-branch rate, so the measured traits fully inform the rate of unmeasured
  # ones. When among_trait_rho < 1, each trait gets its OWN per-branch rate pattern, correlated across
  # traits at rho on the log scale (rho = 0 = independent per-trait rates). This branch assumes the
  # lognormal relaxed clock and Brownian traits, and is kept separate so the rho = 1 path (and every
  # existing simulation: Fig 2, S1, S4) is byte-for-byte unchanged.
  if(among_trait_rho < 1){
    stopifnot(rate_model == "lognormal", trait_model == "BM")
    ne <- nrow(tree$edge); w <- tree$edge.length
    s_shared <- stats::rnorm(ne)
    traits <- matrix(NA_real_, n_tips, n_total)
    cvs <- numeric(n_total); sds <- numeric(n_total)
    for(j in seq_len(n_total)){
      if(sigma <= 0){ r_bj <- rep(1, ne) } else {
        lr   <- -sigma^2 / 2 + sigma * (sqrt(among_trait_rho) * s_shared + sqrt(1 - among_trait_rho) * stats::rnorm(ne))
        r_bj <- pmax(exp(lr), .Machine$double.eps)
      }
      tj <- tree; tj$edge.length <- r_bj * tree$edge.length
      traits[, j] <- ape::rTraitCont(tj, model = "BM", sigma = 1)
      wm <- sum(w * r_bj) / sum(w); cvs[j] <- sqrt(sum(w * (r_bj - wm)^2) / sum(w)) / wm
      lrb <- log(r_bj); lwm <- sum(w * lrb) / sum(w); sds[j] <- sqrt(sum(w * (lrb - lwm)^2) / sum(w))
    }
    rownames(traits) <- tree$tip.label; colnames(traits) <- paste0("t", seq_len(n_total))
    measured <- traits[, seq_len(n_measured), drop = FALSE]
    trait_tree <- traittree::scale_branches_multidimensional(
      tree = tree, traits = data.frame(species = rownames(measured), measured, check.names = FALSE))
    return(list(time_tree = tree, trait_tree = trait_tree, traits_full = traits, traits_measured = measured,
                rate_cv = mean(cvs), rate_sd = mean(sds)))
  }
  # Per-branch rate multipliers r_b; ALL traits on a branch share this rate (the mechanism by which
  # measured traits inform unmeasured ones). Default is an uncorrelated lognormal relaxed clock
  # (sigma = SD of log-rate, mean-1 scaling), the standard divergence-dating rate model: rate
  # heterogeneity is then in portable units and can reach realistic magnitudes. The legacy
  # "bm_rate_trait" model (rate = squared rate-as-a-trait BM) is kept for reference.
  if(rate_model == "lognormal"){
    r_b <- if(sigma <= 0) rep(1, nrow(tree$edge))
           else stats::rlnorm(nrow(tree$edge), meanlog = -sigma^2 / 2, sdlog = sigma)
  } else {
    node_rates <- ape::rTraitCont(tree, model = "BM", sigma = sigma, root.value = 0.1, ancestor = TRUE)
    r_b <- ((node_rates[tree$edge[, 1]] + node_rates[tree$edge[, 2]]) / 2)^2
  }
  r_b <- pmax(r_b, .Machine$double.eps)
  tree_rs <- tree; tree_rs$edge.length <- r_b * tree$edge.length
  # Realized among-branch rate heterogeneity, length-weighted by time-branch length (matches the
  # real-data estimator and is robust to very short branches). rate_cv (CV of rates) is the figure's
  # x-axis; rate_sd (SD of log-rate) is stored in case a reviewer prefers the relaxed-clock parameter.
  w  <- tree$edge.length; wm <- sum(w * r_b) / sum(w)
  rate_cv <- sqrt(sum(w * (r_b - wm)^2) / sum(w)) / wm
  lr <- log(r_b); lwm <- sum(w * lr) / sum(w)
  rate_sd <- sqrt(sum(w * (lr - lwm)^2) / sum(w))
  # Trait evolution model on the rate-scaled tree (tree_rs). BM: Brownian motion (main Fig 2). OU: pull
  # toward an optimum. EB: rate declines through (original) time. two_rate: one clade evolves faster.
  # OU/EB/two_rate are layered on the same rate backbone so the rate-CV axis stays comparable across
  # models (this figure asks whether the phase diagram is robust to the trait-evolution process).
  tt <- tree_rs
  if(trait_model == "EB"){
    dep  <- ape::node.depth.edgelength(tree)                 # time from root (original dated tree)
    tmid <- (dep[tree$edge[, 1]] + dep[tree$edge[, 2]]) / 2
    eb_a <- log(0.1) / max(dep)                              # rate at tips = 0.1x rate at root
    tt$edge.length <- tt$edge.length * exp(eb_a * tmid)
  } else if(trait_model == "two_rate"){
    csize <- ape::node.depth(tree)                           # tips descending from each node
    internal <- (n_tips + 1):(n_tips + tree$Nnode)
    focal <- internal[which.min(abs(csize[internal] - n_tips / 3))]
    kids <- split(tree$edge[, 2], tree$edge[, 1]); keep <- focal; st <- focal
    while(length(st)){ cur <- st[1]; st <- st[-1]
      ch <- kids[[as.character(cur)]]; if(!is.null(ch)){ keep <- c(keep, ch); st <- c(st, ch) } }
    inclade <- tree$edge[, 2] %in% keep
    tt$edge.length[inclade] <- tt$edge.length[inclade] * 4   # focal clade evolves 4x faster
  }
  if(trait_model == "OU"){
    alpha <- 1.5 / max(ape::node.depth.edgelength(tt))       # ~2 phylogenetic half-lives over tree height
    traits <- vapply(seq_len(n_total), function(j)
      ape::rTraitCont(tt, model = "OU", sigma = 1, alpha = alpha, theta = 0, root.value = 0), numeric(n_tips))
  } else {
    traits <- vapply(seq_len(n_total), function(j) ape::rTraitCont(tt, model = "BM", sigma = 1), numeric(n_tips))
  }
  # Correlated traits. Simulated traits are independent by default, which makes an n_total-trait pool
  # n_total independent axes. Real trait sets are nothing like that: the eight mammal traits used here
  # have mean pairwise |r| = 0.69 and about 1.8 effective dimensions, the seven bird traits 0.57 and
  # about 2.1. Multiplying independent Brownian traits by the Cholesky factor of an equicorrelation
  # matrix leaves them multivariate Brownian, with cross-trait covariance trait_cor, and preserves
  # per-trait variance, so this changes redundancy alone and nothing else.
  if(trait_cor > 0 && n_total > 1){
    R <- matrix(trait_cor, n_total, n_total); diag(R) <- 1
    traits <- traits %*% chol(R)
  }
  rownames(traits) <- tree$tip.label; colnames(traits) <- paste0("t", seq_len(n_total))
  measured <- traits[, seq_len(n_measured), drop = FALSE]
  # Phylogenetic resolution (Supplementary Fig.). Traits and the true (full) space were simulated on
  # the fully resolved tree above; here we randomly collapse internal nodes to phylo_resolution before
  # the phylogenetic tools ever see the tree, so both the time tree and the trait-scaled tree (rebuilt
  # from measured traits on the collapsed topology) reflect a practitioner's incompletely resolved
  # phylogeny. phylo_resolution = 1 (default) leaves every existing simulation unchanged.
  if(phylo_resolution < 1) tree <- collapse_to_resolution(tree, phylo_resolution)
  trait_tree <- traittree::scale_branches_multidimensional(
    tree = tree, traits = data.frame(species = rownames(measured), measured, check.names = FALSE))
  list(time_tree = tree, trait_tree = trait_tree, traits_full = traits, traits_measured = measured,
       rate_cv = rate_cv, rate_sd = rate_sd)
}

#' Surrogacy of fric/occbin/fd_dendro for one eval trait set, given fixed cell orders.
.eval_surrogacy <- function(cbs, orders, eval_traits, pca_axes = 4, occbin_bins = 4,
                            pct_iter = seq(0.05, 1, by = 0.05)){
  species <- cbs$species
  et <- if(!is.null(pca_axes) && ncol(eval_traits) > pca_axes) reduce_traits_pca(eval_traits, n_axes = pca_axes) else eval_traits
  et <- et[species, , drop = FALSE]

  # fric + occbin (extent): reuse area_fd_metrics machinery
  ctx <- make_metric_context(et, metrics = c("fric","occbin"), occbin_bins = occbin_bins)
  ord <- c(orders, list(
    max_fric   = greedy_fric_ceiling(et, cbs, max_area_frac = 1)$order,
    max_occbin = greedy_area_coverage(metric_incidence("occbin", cbs, ctx), max_area_frac = 1)$order))
  curves <- lapply(ord, function(o) area_metrics_curve(o, cbs, et, ctx, pct_iter))

  # fd_dendro (representation): weighted dendrogram-branch coverage
  fdend  <- functional_dendrogram(et)
  fd_ctx <- tree_branch_context(fdend, cbs, weight_by_range = FALSE)
  ord_fd <- greedy_area_pd(fdend, cbs, max_area_frac = 1)$order
  fd_auc <- sapply(c(orders, list(max_fd = ord_fd)), function(o){
    crv <- endemism_captured_curve(o, fd_ctx, pct_iter, cbs$n_cells); .trapz_auc(crv$area_frac, crv$captured_frac) })

  surr <- function(aucs, ceil) c(time  = (aucs[["max_pd_time"]]  - aucs[["random"]]) / (aucs[[ceil]] - aucs[["random"]]),
                                  trait = (aucs[["max_pd_trait"]] - aucs[["random"]]) / (aucs[[ceil]] - aucs[["random"]]))
  a_fric   <- vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv$fric),   numeric(1))
  a_occbin <- vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv$occbin), numeric(1))
  rbind(
    data.frame(metric = "fric",      t(surr(as.list(a_fric),   "max_fric"))),
    data.frame(metric = "occbin",    t(surr(as.list(a_occbin), "max_occbin"))),
    data.frame(metric = "fd_dendro", t(surr(as.list(fd_auc),   "max_fd")))
  )
}

#' One replicate evaluated on BOTH measured-only and the full trait space.
incomplete_surrogacy_one <- function(n_tips = 200, n_total = 8, n_measured = 4, sigma = 0.05,
                                     pca_axes = 4, occbin_bins = 4, seed = NULL){
  sim <- simulate_incomplete_one(n_tips, n_total, n_measured, sigma, seed = seed)
  cbs <- .identity_cbs(rownames(sim$traits_full))
  orders <- list(random       = sample(cbs$n_cells),
                 max_pd_time   = greedy_area_pd(sim$time_tree,  cbs, max_area_frac = 1)$order,
                 max_pd_trait  = greedy_area_pd(sim$trait_tree, cbs, max_area_frac = 1)$order)
  meas <- .eval_surrogacy(cbs, orders, sim$traits_measured, pca_axes, occbin_bins); meas$eval <- "measured"
  full <- .eval_surrogacy(cbs, orders, sim$traits_full,     pca_axes, occbin_bins); full$eval <- "full"
  out <- rbind(meas, full)
  out$n_measured <- n_measured; out$n_total <- n_total; out$sigma <- sigma
  out
}

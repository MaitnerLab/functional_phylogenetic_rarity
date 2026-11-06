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

# include_sqrt_time adds a FOURTH tool: greedy max-PD on a dated tree whose branch lengths have been
# square-root transformed. Under Brownian motion the expected Euclidean phenotypic displacement over
# a branch grows with the square root of its duration rather than linearly (Letten & Cornwell 2015),
# so this arm asks whether correcting that functional form alone, using no trait data, is enough.
# Defaults to FALSE so that the existing drivers and their cached outputs are unaffected.
# include_blend adds the OTHER way of combining traits and phylogeny (Cadotte, Albert & Walker 2013):
# blend the pairwise distance matrices, D = a * D_phylo + (1 - a) * D_trait, build a UPGMA tree from
# the result, and select on that. Three arms are added: the blend built on the DATED tree at two
# mixing weights, and the blend built on the TRAIT-SCALED tree, which asks whether rescaling helps
# even when blending is the vehicle. Real-data versions of these comparisons (scripts 22 to 24) hold
# rate heterogeneity fixed at whatever birds and mammals have and use a trait space of only 7 or 8
# axes; running them here varies rate heterogeneity and scores against a large unmeasured space.
# include_corr additionally scores every tool the way the REAL-DATA comparisons did: correlation
# between the tool's nearest-neighbour distinctiveness and nearest-neighbour uniqueness in the full
# trait space. Scoring both ways on identical data isolates whether the real-data and simulation
# results disagree because of the target metric rather than the data.
#
# include_cv_blend adds a blend whose mixing weight is CROSS-VALIDATED within the measured traits:
# each measured trait is held out in turn, the weight is chosen to predict it from the others plus
# the phylogeny, and only then is the tuned blend scored against the full space. This is the weight a
# practitioner could actually obtain. a_oracle_corr, chosen against the full space, is returned
# alongside it so the cost of honest tuning is visible.
three_way_one <- function(n_tips = 200, n_total = 8, n_measured = 4, sigma = 0.05,
                          pca_axes = 4, occbin_bins = 4, pct_iter = seq(0.05, 1, by = 0.05), seed = NULL,
                          rate_model = "lognormal", trait_model = "BM", among_trait_rho = 1,
                          tree_gen = "yule", trait_cor = 0, phylo_resolution = 1,
                          include_sqrt_time = FALSE, include_blend = FALSE,
                          include_corr = FALSE, include_cv_blend = FALSE,
                          a_grid = seq(0, 1, by = 0.125), max_folds = 6L,
                          eval_target = c("full", "heldout")){
  # eval_target = "heldout" scores every tool against the UNMEASURED traits only (the full pool minus
  # the measured subset), so that no tool can score by returning its own inputs. Direct FD and the
  # trait-scaled tree still see only the measured traits. Answers the circularity concern raised on
  # the manuscript (C. Violle, Nov 2026); undefined at full coverage.
  eval_target <- match.arg(eval_target)
  sim <- simulate_incomplete_one(n_tips, n_total, n_measured, sigma, seed = seed,
                                 rate_model = rate_model, trait_model = trait_model,
                                 among_trait_rho = among_trait_rho, trait_cor = trait_cor,
                                 tree_gen = tree_gen, phylo_resolution = phylo_resolution)
  cbs <- .identity_cbs(rownames(sim$traits_full)); species <- cbs$species

  # full-trait functional space = the evaluation target (or the held-out traits only)
  tgt_traits <- if(eval_target == "heldout"){
    stopifnot(n_measured < n_total)
    sim$traits_full[, setdiff(colnames(sim$traits_full), colnames(sim$traits_measured)), drop = FALSE]
  } else sim$traits_full
  et_full <- if(ncol(tgt_traits) > pca_axes) reduce_traits_pca(tgt_traits, n_axes = pca_axes) else tgt_traits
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
  if(include_sqrt_time){
    sqrt_tree <- sim$time_tree; sqrt_tree$edge.length <- sqrt(sqrt_tree$edge.length)
    base$time_sqrt <- greedy_area_pd(sqrt_tree, cbs, max_area_frac = 1)$order
  }
  if(include_blend){
    nm <- function(m) m / max(m)
    # the blend's trait component is the MEASURED functional space, exactly what the direct-FD tool
    # sees, so no arm gets access to traits another arm cannot use
    D_tr    <- nm(as.matrix(stats::dist(et_meas[species, , drop = FALSE])))
    D_time  <- nm(cophenetic.phylo(sim$time_tree))[species, species]
    D_trait <- nm(cophenetic.phylo(sim$trait_tree))[species, species]
    upgma_order <- function(D){
      ph <- ape::as.phylo(stats::hclust(stats::as.dist(D), method = "average"))
      greedy_area_pd(ph, cbs, max_area_frac = 1)$order
    }
    base$blend_time_a12  <- upgma_order(0.125 * D_time  + 0.875 * D_tr)
    base$blend_time_a25  <- upgma_order(0.250 * D_time  + 0.750 * D_tr)
    base$blend_trait_a25 <- upgma_order(0.250 * D_trait + 0.750 * D_tr)
  }
  A <- .auc_full(cbs, base, et_full, ctx_full, fd_ctx_full, pct_iter)

  # tool 3 (direct FD) orderings are metric-specific and built from MEASURED traits; score on full
  auc_full_of <- function(order, metric) if(metric == "fd_dendro"){
      crv <- endemism_captured_curve(order, fd_ctx_full, pct_iter, cbs$n_cells); .trapz_auc(crv$area_frac, crv$captured_frac)
    } else { cv <- area_metrics_curve(order, cbs, et_full, ctx_full, pct_iter); .trapz_auc(cv$area_frac, cv[[metric]]) }
  o_fd  <- list(fric      = greedy_fric_ceiling(et_meas, cbs, max_area_frac = 1)$order,
                occbin    = greedy_area_coverage(metric_incidence("occbin", cbs, ctx_meas), max_area_frac = 1)$order,
                fd_dendro = greedy_area_pd(fdend_meas, cbs, max_area_frac = 1)$order)
  # ---- correlation-style scoring, matching the real-data comparisons ------------------------------
  CORR <- NULL; CVOUT <- NULL
  if(include_corr || include_cv_blend){
    nmz  <- function(m) m / max(m)
    nnd  <- function(D){ diag(D) <- Inf; apply(D, 1, min) }
    nn_x <- function(X){ D <- as.matrix(stats::dist(X)); diag(D) <- Inf; apply(D, 1, min) }
    tgt      <- nn_x(et_full)                                    # truth, same space the AUC targets
    D_time_m  <- nmz(cophenetic.phylo(sim$time_tree))[species, species]
    D_trait_m <- nmz(cophenetic.phylo(sim$trait_tree))[species, species]
    D_tr_m    <- nmz(as.matrix(stats::dist(et_meas[species, , drop = FALSE])))
    if(include_corr){
      nn_tree <- function(ph){ D <- nmz(cophenetic.phylo(ph))[species, species]; nnd(D) }
      CORR <- list(time  = cor(nn_tree(sim$time_tree),  tgt),
                   trait = cor(nn_tree(sim$trait_tree), tgt),
                   fd    = cor(nn_x(et_meas[species, , drop = FALSE]), tgt))
      if(include_sqrt_time){ st <- sim$time_tree; st$edge.length <- sqrt(st$edge.length)
                             CORR$time_sqrt <- cor(nn_tree(st), tgt) }
      CORR$blend_time_a12  <- cor(nnd(0.125 * D_time_m + 0.875 * D_tr_m), tgt)
      CORR$blend_time_a25  <- cor(nnd(0.250 * D_time_m + 0.750 * D_tr_m), tgt)
      CORR$blend_trait_a25 <- cor(nnd(0.250 * D_trait_m + 0.750 * D_tr_m), tgt)
    }
    if(include_cv_blend){
      # A blend needs a weight, and comparing two blends at ONE fixed weight confounds the choice of
      # phylogenetic component with the choice of weight: the dated and the rescaled component do not
      # want the same weight, so whichever the fixed value happens to suit will look better. Both
      # components are therefore tuned separately, by the same rule a practitioner would use.
      #
      # The tuning criterion is the distance-structure ("Mantel-style") one the manuscript describes:
      # hold out each measured trait in turn, rebuild the trait distances from the remaining traits,
      # and pick the weight whose blended matrix best reproduces the held-out trait's own distance
      # matrix over all pairs. Script 27 showed this is the stable choice: it lands within one grid
      # step of the best weight in every real subset tested, against two thirds of the time for the
      # nearest-neighbour criterion it replaces here.
      meas <- sim$traits_measured[species, , drop = FALSE]       # raw measured traits, as a user has
      k <- ncol(meas)
      lt <- lower.tri(D_time_m)                                  # fixed pair index, all pairs
      tune_a <- function(D_phy){
        if(k < 2) return(NA_real_)
        folds <- if(k <= max_folds) seq_len(k) else sample.int(k, max_folds)
        cvmat <- vapply(folds, function(j){
          D_rest <- nmz(as.matrix(stats::dist(meas[, -j, drop = FALSE])))
          Hv     <- nmz(as.matrix(stats::dist(meas[, j, drop = FALSE])))[lt]
          vapply(a_grid, function(a) cor((a * D_phy + (1 - a) * D_rest)[lt], Hv), numeric(1))
        }, numeric(length(a_grid)))
        a_grid[which.max(rowMeans(cvmat, na.rm = TRUE))]
      }
      comp <- list(time = D_time_m, trait = D_trait_m)
      CVOUT <- list()
      for(nm_c in names(comp)){
        D_phy <- comp[[nm_c]]
        a_cv  <- tune_a(D_phy)
        # the oracle weight is reported for comparison only; it is never used to tune
        perf  <- vapply(a_grid, function(a) cor(nnd(a * D_phy + (1 - a) * D_tr_m), tgt), numeric(1))
        CVOUT[[paste0("a_cv_", nm_c)]]          <- a_cv
        CVOUT[[paste0("a_oracle_", nm_c)]]      <- a_grid[which.max(perf)]
        CVOUT[[paste0("corr_cv_", nm_c)]]       <- if(is.na(a_cv)) NA_real_ else perf[match(a_cv, a_grid)]
        CVOUT[[paste0("corr_oracle_", nm_c)]]   <- max(perf)
        if(!is.na(a_cv))
          base[[paste0("blend_cv_", nm_c)]] <- greedy_area_pd(
            ape::as.phylo(stats::hclust(stats::as.dist(a_cv * D_phy + (1 - a_cv) * D_tr_m),
                                        method = "average")), cbs, max_area_frac = 1)$order
      }
    }
  }
  cv_arms <- intersect(c("blend_cv_time", "blend_cv_trait"), names(base))
  if(!is.null(CVOUT) && length(cv_arms)){
    z <- .auc_full(cbs, base[cv_arms], et_full, ctx_full, fd_ctx_full, pct_iter)
    for(mt in names(A)) for(nm_c in cv_arms) A[[mt]][[nm_c]] <- z[[mt]][[nm_c]]
  }

  # full-trait greedy ceiling (reference/surrogacy denominator), per metric
  o_ceil <- list(fric      = greedy_fric_ceiling(et_full, cbs, max_area_frac = 1)$order,
                 occbin    = greedy_area_coverage(metric_incidence("occbin", cbs, ctx_full), max_area_frac = 1)$order,
                 fd_dendro = greedy_area_pd(fdend_full, cbs, max_area_frac = 1)$order)

  do.call(rbind, lapply(c("fric","occbin","fd_dendro"), function(mt){
    out <- data.frame(metric = mt, sigma = sigma, n_measured = n_measured, n_total = n_total,
               trait_cor = trait_cor, eval_target = eval_target,
               frac_measured = n_measured / n_total, rate_cv = sim$rate_cv, rate_sd = sim$rate_sd,
               auc_random = A[[mt]][["random"]],
               auc_time   = A[[mt]][["time"]],
               auc_trait  = A[[mt]][["trait"]],
               auc_fd     = auc_full_of(o_fd[[mt]],   mt),
               auc_ceil   = auc_full_of(o_ceil[[mt]], mt))
    if(include_sqrt_time) out$auc_time_sqrt <- A[[mt]][["time_sqrt"]]
    if(include_blend){
      out$auc_blend_time_a12  <- A[[mt]][["blend_time_a12"]]
      out$auc_blend_time_a25  <- A[[mt]][["blend_time_a25"]]
      out$auc_blend_trait_a25 <- A[[mt]][["blend_trait_a25"]]
    }
    if(!is.null(CORR)) for(nm in names(CORR)) out[[paste0("corr_", nm)]] <- CORR[[nm]]
    if(!is.null(CVOUT)){
      for(nm_c in c("time", "trait")){
        out[[paste0("a_cv_", nm_c)]]        <- CVOUT[[paste0("a_cv_", nm_c)]]
        out[[paste0("a_oracle_", nm_c)]]    <- CVOUT[[paste0("a_oracle_", nm_c)]]
        out[[paste0("corr_blend_cv_", nm_c)]]     <- CVOUT[[paste0("corr_cv_", nm_c)]]
        out[[paste0("corr_blend_oracle_", nm_c)]] <- CVOUT[[paste0("corr_oracle_", nm_c)]]
        arm <- paste0("blend_cv_", nm_c)
        out[[paste0("auc_blend_cv_", nm_c)]] <-
          if(!is.null(A[[mt]][[arm]])) A[[mt]][[arm]] else NA_real_
      }
    }
    out
  }))
}

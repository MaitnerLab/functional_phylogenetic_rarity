# Area-based (site-level) surrogacy driver (script 11), for MULTIPLE FD-coverage metrics.
#
# Area analogue of calc_species_level_surrogacy(): the unit of selection is the grid cell.
# For each replicate it builds cell orders and measures how much functional diversity is
# captured vs. fraction of AREA, for random / max-metric / max-PD(time) / max-PD(trait) orders,
# all seeded with the same locked-in protected-area cells. Surrogacy is computed PER METRIC:
#   surrogacy = (AUC_maxPD - AUC_random) / (AUC_maxMETRIC - AUC_random).
#
# Metrics (see R/area_fd_metrics.R): "fric" (convex-hull FRic, Mazel-comparable but saturates
# at the hull vertices), "occbin" (occupied-bin richness, rewards interior filling), "repcov"
# (functional-representation coverage, fraction of species with a protected species within eps).
# Each metric has its OWN ceiling order (greedy that maximises that metric via greedy_area_
# coverage); random and the two max-PD orders are shared across metrics.
#
# cbs is built ONCE (replicate-invariant); trees/traits vary per replicate. Traits are reduced
# to n_axes leading PCA axes for the FD space (default via pca_axes; FD literature favours ~4).
#
#' @param protected_cells Terra cell ids to lock in first (mapped to cbs positions internally).
#' @param pca_axes / pca_variance Reduce traits to a fixed number of axes (pca_axes, preferred)
#'   or to a variance fraction, before the FD metrics. NULL/NULL keeps raw traits.
#' @param metrics Which FD-coverage metrics to compute (subset of fric/occbin/repcov).
#' @param occbin_bins,repcov_epsilon Metric parameters (see make_metric_context()).
#' @return list(surrogacy_scores, summary), each with a `metric` column.

library(parallel)
library(foreach)
library(doParallel)
library(ape)
library(arrow)
library(Matrix)
library(geometry)

calc_area_level_surrogacy <- function(occurrence_folder,
                                      time_trees,
                                      trait_tree_dir,
                                      trait_dir,
                                      output_base_dir,
                                      protected_cells = NULL,
                                      pct_iter_area = c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5),
                                      max_area_frac = 0.5,
                                      pca_variance = NULL,
                                      pca_axes = NULL,
                                      metrics = c("fric","occbin","repcov"),
                                      occbin_bins = 4,
                                      repcov_epsilon = NULL,
                                      min_coverage = 0.01,
                                      n_reps = NULL,
                                      ncores = 2,
                                      blend_a = NULL,
                                      overwrite = FALSE){

  source("R/build_cbs.R")
  source("R/greedy_area_pd.R")
  source("R/greedy_area_coverage.R")
  source("R/greedy_fric_ceiling.R")
  source("R/area_fd_metrics.R")
  source("R/reduce_traits_pca.R")
  source("R/protected_area_cells.R") # locked_cells_from_pa()
  source("R/get_aucs.R")             # .trapz_auc()

  trait_files <- list.files(trait_dir, pattern = ".rds", full.names = TRUE)
  trait_trees <- list.files(trait_tree_dir, pattern = ".tre", full.names = TRUE)
  time_trees  <- readRDS(time_trees)

  if(!is.null(n_reps)){
    trait_files <- trait_files[order(readr::parse_number(basename(trait_files)))]
    trait_files <- utils::head(trait_files, n_reps)
  }

  # cbs is replicate-invariant: build once from the first tree's tips
  tip_ref <- read.tree(trait_trees[1])$tip.label
  cbs <- build_cbs(occurrence_folder, tree_tips = tip_ref, min_coverage = min_coverage)
  locked_cells <- if(!is.null(protected_cells)) locked_cells_from_pa(protected_cells, cbs) else NULL

  # one output sub-folder per cell order: shared (random + 2 max-PD) + one ceiling per metric
  # blend_a adds the other route to combining (Cadotte et al. 2013): mix the scaled patristic
  # distances of the time-scaled and trait-scaled trees with the measured trait distances, then UPGMA
  # so the result can drive the same greedy cell accumulation as every other order. Costs one
  # species x species matrix per replicate, so it is off by default.
  order_types <- c("random_area", "max_pd_time_area", "max_pd_trait_area",
                   if(!is.null(blend_a)) "max_pd_blend_area",
                   paste0("max_", metrics, "_area"))
  for(d in order_types){
    if(!dir.exists(file.path(output_base_dir, d))) dir.create(file.path(output_base_dir, d), recursive = TRUE)
  }

  # per-replicate tasks carry only that replicate's time tree (do not export the full multiphylo)
  tasks <- lapply(seq_along(trait_files), function(f){
    it <- readr::parse_number(basename(trait_files[f]))
    list(iter            = it,
         trait_file      = trait_files[f],
         trait_tree_file = paste(unlist(strsplit(trait_trees[f], split = "[0-9]+")),
                                 collapse = as.character(it)),
         time_tree       = time_trees[[it]])
  })
  rm(time_trees)

  cl <- makePSOCKcluster(ncores)
  registerDoParallel(cl)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)

  `%dopar%` <- foreach::`%dopar%`

  foreach(task = tasks, .packages = c("ape","arrow","Matrix","geometry","FNN")) %dopar% {

    source("R/build_cbs.R"); source("R/greedy_area_pd.R"); source("R/greedy_area_coverage.R")
    source("R/greedy_fric_ceiling.R"); source("R/area_fd_metrics.R"); source("R/reduce_traits_pca.R")
    source("R/robust_convhulln.R")

    i <- task$iter
    done <- file.exists(file.path(output_base_dir, order_types, paste0(order_types, i, ".gz.parquet")))
    if(all(done) && !overwrite) return(invisible(NULL))

    traits_i <- readRDS(task$trait_file)
    traits_i <- if(!is.null(pca_axes)) reduce_traits_pca(traits_i, n_axes = pca_axes)
                else if(!is.null(pca_variance)) reduce_traits_pca(traits_i, variance_retained = pca_variance)
                else traits_i
    traits_i <- traits_i[cbs$species, , drop = FALSE] # align FD space to the selectable species

    ctx <- make_metric_context(traits_i, metrics = metrics,
                               occbin_bins = occbin_bins, repcov_epsilon = repcov_epsilon)

    # cell orders (all seeded with locked_cells)
    orders <- list()
    ro <- c(as.integer(locked_cells), sample(setdiff(seq_len(cbs$n_cells), locked_cells)))
    orders[["random_area"]]       <- ro[seq_len(min(length(ro), floor(max_area_frac * cbs$n_cells)))]
    orders[["max_pd_time_area"]]  <- greedy_area_pd(task$time_tree, cbs, locked_cells = locked_cells,
                                                    max_area_frac = max_area_frac)$order
    if(!is.null(blend_a)){
      nm <- function(m) m / max(m)
      spp <- cbs$species
      tt_i <- read.tree(task$trait_tree_file)
      D_trait <- nm(cophenetic.phylo(keep.tip(tt_i, spp)))[spp, spp]
      D_tr    <- nm(as.matrix(stats::dist(traits_i[spp, , drop = FALSE])))
      Dc <- blend_a * D_trait + (1 - blend_a) * D_tr
      rm(D_trait, D_tr); gc()
      blend_tree <- ape::as.phylo(stats::hclust(stats::as.dist(Dc), method = "average"))
      rm(Dc); gc()
      orders[["max_pd_blend_area"]] <- greedy_area_pd(blend_tree, cbs, locked_cells = locked_cells,
                                                      max_area_frac = max_area_frac)$order
      rm(blend_tree); gc()
    }
    orders[["max_pd_trait_area"]] <- greedy_area_pd(read.tree(task$trait_tree_file), cbs,
                                                    locked_cells = locked_cells, max_area_frac = max_area_frac)$order
    for(m in metrics){
      orders[[paste0("max_", m, "_area")]] <- if(m == "fric")
        greedy_fric_ceiling(traits_i, cbs, locked_cells = locked_cells, max_area_frac = max_area_frac)$order
      else greedy_area_coverage(metric_incidence(m, cbs, ctx), locked_cells = locked_cells,
                                max_area_frac = max_area_frac)$order
    }

    # one walk per order returns ALL metric values vs area; write one parquet per order
    for(ot in names(orders)){
      crv <- area_metrics_curve(orders[[ot]], cbs, traits_i, ctx, pct_iter_area)
      # (re)create the folder: an empty one can be removed by git while the curve is computed
      if(!dir.exists(file.path(output_base_dir, ot))) dir.create(file.path(output_base_dir, ot), recursive = TRUE, showWarnings = FALSE)
      arrow::write_parquet(crv, file.path(output_base_dir, ot, paste0(ot, i, ".gz.parquet")))
    }

    return(invisible(NULL))
  }

  # --- AUCs + surrogacy, per metric ----------------------------------------

  # AUC of metric column `m` (integrated over area_frac) for every replicate of an order type
  auc_of <- function(order_dir, m){
    files <- list.files(file.path(output_base_dir, order_dir), pattern = order_dir, full.names = TRUE)
    do.call(rbind, lapply(files, function(f){
      d <- as.data.frame(arrow::read_parquet(f))
      data.frame(iteration = readr::parse_number(basename(f)),
                 AUC = .trapz_auc(d[["area_frac"]], d[[m]]))
    }))
  }

  all_scores <- NULL
  for(m in metrics){
    r  <- auc_of("random_area", m);       names(r)[2]  <- "random_AUC"
    pt <- auc_of("max_pd_time_area", m);  names(pt)[2] <- "pd_time_AUC"
    pb <- if(!is.null(blend_a)){ z <- auc_of("max_pd_blend_area", m); names(z)[2] <- "pd_blend_AUC"; z } else NULL
    pr <- auc_of("max_pd_trait_area", m); names(pr)[2] <- "pd_trait_AUC"
    mx <- auc_of(paste0("max_", m, "_area"), m); names(mx)[2] <- "max_AUC"

    j <- Reduce(function(a, b) merge(a, b, by = "iteration"),
                c(list(r, pt, pr), if(!is.null(pb)) list(pb), list(mx)))
    j$metric <- m
    denom <- j$max_AUC - j$random_AUC
    j$surrogacy_time_for_fd  <- (j$pd_time_AUC  - j$random_AUC) / denom
    j$surrogacy_trait_for_fd <- (j$pd_trait_AUC - j$random_AUC) / denom
    if(!is.null(blend_a)) j$surrogacy_blend_for_fd <- (j$pd_blend_AUC - j$random_AUC) / denom
    all_scores <- rbind(all_scores, j)
  }

  # per-metric summary across replicates
  agg <- function(df){
    st <- df$surrogacy_time_for_fd; sr <- df$surrogacy_trait_for_fd
    sb <- if(!is.null(blend_a)) df$surrogacy_blend_for_fd else NULL
    data.frame(metric = df$metric[1], n_replicates = nrow(df),
               mean_surrogacy_time = mean(st, na.rm = TRUE), mean_surrogacy_trait = mean(sr, na.rm = TRUE),
               mean_surrogacy_blend = if(is.null(sb)) NA_real_ else mean(sb, na.rm = TRUE),
               pct_trait_over_blend = if(is.null(sb)) NA_real_ else mean(sr > sb, na.rm = TRUE),
               median_surrogacy_time = median(st, na.rm = TRUE), median_surrogacy_trait = median(sr, na.rm = TRUE),
               max_surrogacy_trait = max(sr, na.rm = TRUE),
               pct_trait_better_than_time = mean(sr > st, na.rm = TRUE) * 100,
               pct_trait_over_max = mean(sr > 1, na.rm = TRUE) * 100)
  }
  summary <- do.call(rbind, lapply(split(all_scores, all_scores$metric), agg))
  rownames(summary) <- NULL

  list(surrogacy_scores = all_scores, summary = summary)
}

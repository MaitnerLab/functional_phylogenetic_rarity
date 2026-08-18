# Species-level surrogacy for the FD-COVERAGE metrics (fric, occbin, repcov) - the metric
# extension of the species-level analysis (script 10), and the counterpart of the area-level
# calc_area_level_surrogacy().
#
# The unit of selection is the SPECIES. We reuse the area machinery by treating each species as
# its own "cell" (an identity cbs): then greedy_area_pd() maximises PD over species,
# greedy_area_coverage(metric_incidence(m)) gives each metric's ceiling, and area_metrics_curve()
# measures all metrics vs. fraction of SPECIES. Surrogacy is computed per metric:
#   surrogacy = (AUC_maxPD - AUC_random)/(AUC_maxMETRIC - AUC_random).
#
# This is internally consistent with the area-level analysis and across metrics. It differs
# from the original calc_species_level_surrogacy() (Mazel's penalised GreedyFD envelope for
# FRic): here the FRic ceiling is the exact hull-vertex cover (no n_penalty needed), and PD is
# maximised by marginal-gain (complementarity) rather than GreedyMMD max-min dispersion. Keep
# the original as the direct Mazel comparison; this is the "better-metrics" analysis.
#
#' @param trait_dir,time_trees,trait_tree_dir As in calc_species_level_surrogacy().
#' @param pca_axes/pca_variance Reduce traits to the FD space (unique traits: pca_axes = 4).
#' @param metrics,occbin_bins,repcov_epsilon FD-coverage metrics + their parameters.
#' @param pct_iter Fractions of SPECIES at which the metrics are evaluated.
#' @return list(surrogacy_scores, summary), each with a `metric` column.

library(parallel); library(foreach); library(doParallel)
library(ape); library(arrow); library(Matrix); library(geometry)

calc_species_level_metric_surrogacy <- function(trait_dir,
                                                time_trees,
                                                trait_tree_dir,
                                                output_base_dir,
                                                pct_iter = c(0.02,0.05,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1.0),
                                                pca_variance = NULL,
                                                pca_axes = NULL,
                                                metrics = c("fric","occbin","repcov"),
                                                occbin_bins = 4,
                                                repcov_epsilon = NULL,
                                                n_reps = NULL,
                                                ncores = 2,
                                                overwrite = FALSE){

  source("R/greedy_area_pd.R"); source("R/greedy_area_coverage.R"); source("R/area_fd_metrics.R")
  source("R/reduce_traits_pca.R"); source("R/build_cbs.R"); source("R/get_aucs.R")

  trait_files <- list.files(trait_dir, pattern = ".rds", full.names = TRUE)
  trait_trees <- list.files(trait_tree_dir, pattern = ".tre", full.names = TRUE)
  time_trees  <- readRDS(time_trees)
  if(!is.null(n_reps)){
    trait_files <- trait_files[order(readr::parse_number(basename(trait_files)))]
    trait_files <- utils::head(trait_files, n_reps)
  }

  order_types <- c("random", "max_pd_time", "max_pd_trait", paste0("max_", metrics))
  for(d in order_types){
    if(!dir.exists(file.path(output_base_dir, d))) dir.create(file.path(output_base_dir, d), recursive = TRUE)
  }

  tasks <- lapply(seq_along(trait_files), function(f){
    it <- readr::parse_number(basename(trait_files[f]))
    list(iter = it, trait_file = trait_files[f],
         trait_tree_file = paste(unlist(strsplit(trait_trees[f], split = "[0-9]+")), collapse = as.character(it)),
         time_tree = time_trees[[it]])
  })
  rm(time_trees)

  cl <- makePSOCKcluster(ncores); registerDoParallel(cl)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`

  foreach(task = tasks, .packages = c("ape","arrow","Matrix","geometry","FNN")) %dopar% {

    source("R/greedy_area_pd.R"); source("R/greedy_area_coverage.R"); source("R/greedy_fric_ceiling.R")
    source("R/area_fd_metrics.R"); source("R/reduce_traits_pca.R"); source("R/build_cbs.R"); source("R/robust_convhulln.R")

    i <- task$iter
    done <- file.exists(file.path(output_base_dir, order_types, paste0(order_types, i, ".gz.parquet")))
    if(all(done) && !overwrite) return(invisible(NULL))

    traits_i <- readRDS(task$trait_file)
    traits_i <- if(!is.null(pca_axes)) reduce_traits_pca(traits_i, n_axes = pca_axes)
                else if(!is.null(pca_variance)) reduce_traits_pca(traits_i, variance_retained = pca_variance)
                else traits_i

    # identity cbs: each species is its own "cell"
    species <- rownames(traits_i)
    n <- length(species)
    cbs <- list(matrix = Matrix::sparseMatrix(i = seq_len(n), j = seq_len(n), x = 1,
                                              dims = c(n, n), dimnames = list(species, species)),
                species = species, cells = species, n_cells = n, n_species = n)

    ctx <- make_metric_context(traits_i[species, , drop = FALSE], metrics = metrics,
                               occbin_bins = occbin_bins, repcov_epsilon = repcov_epsilon)

    orders <- list()
    orders[["random"]]       <- sample(n)
    orders[["max_pd_time"]]  <- greedy_area_pd(task$time_tree, cbs, max_area_frac = 1)$order
    orders[["max_pd_trait"]] <- greedy_area_pd(read.tree(task$trait_tree_file), cbs, max_area_frac = 1)$order
    for(m in metrics){
      orders[[paste0("max_", m)]] <- if(m == "fric")
        greedy_fric_ceiling(traits_i[species, , drop = FALSE], cbs, max_area_frac = 1)$order
      else greedy_area_coverage(metric_incidence(m, cbs, ctx), max_area_frac = 1)$order
    }

    for(ot in names(orders)){
      crv <- area_metrics_curve(orders[[ot]], cbs, traits_i, ctx, pct_iter)
      arrow::write_parquet(crv, file.path(output_base_dir, ot, paste0(ot, i, ".gz.parquet")))
    }
    return(invisible(NULL))
  }

  # --- AUCs + surrogacy, per metric (x = fraction of species) ---------------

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
    r  <- auc_of("random", m);       names(r)[2]  <- "random_AUC"
    pt <- auc_of("max_pd_time", m);  names(pt)[2] <- "pd_time_AUC"
    pr <- auc_of("max_pd_trait", m); names(pr)[2] <- "pd_trait_AUC"
    mx <- auc_of(paste0("max_", m), m); names(mx)[2] <- "max_AUC"
    j <- Reduce(function(a, b) merge(a, b, by = "iteration"), list(r, pt, pr, mx))
    j$metric <- m
    denom <- j$max_AUC - j$random_AUC
    j$surrogacy_time_for_fd  <- (j$pd_time_AUC  - j$random_AUC) / denom
    j$surrogacy_trait_for_fd <- (j$pd_trait_AUC - j$random_AUC) / denom
    all_scores <- rbind(all_scores, j)
  }

  agg <- function(df){
    st <- df$surrogacy_time_for_fd; sr <- df$surrogacy_trait_for_fd
    data.frame(metric = df$metric[1], n_replicates = nrow(df),
               mean_surrogacy_time = mean(st, na.rm = TRUE), mean_surrogacy_trait = mean(sr, na.rm = TRUE),
               median_surrogacy_time = median(st, na.rm = TRUE), median_surrogacy_trait = median(sr, na.rm = TRUE),
               max_surrogacy_trait = max(sr, na.rm = TRUE),
               pct_trait_better_than_time = mean(sr > st, na.rm = TRUE) * 100,
               pct_trait_over_max = mean(sr > 1, na.rm = TRUE) * 100)
  }
  summary <- do.call(rbind, lapply(split(all_scores, all_scores$metric), agg))
  rownames(summary) <- NULL

  list(surrogacy_scores = all_scores, summary = summary)
}

# Dendrogram-FD surrogacy (area level): a THIRD functional-amount response metric alongside
# convex-hull FRic and occupied-bin richness (script 11).
#
# Functional dendrogram FD (Petchey & Gaston 2002, 2006) is the functional twin of Faith's PD:
# cluster the trait axes into a dendrogram and sum the branch lengths spanned by the protected
# species. Unlike convex-hull FRic (set by the vertices, so it saturates), an interior/intermediate
# species still adds branch length, so dendrogram FD is density-aware, like occbin, but in a
# branch-length currency directly comparable to PD. "FD captured by a cell set" = weighted coverage
# of the dendrogram's branches (each branch counted once, weighted by its length).
#
# Measured along the SAME max-PD cell orders as the main analysis (max_pd_time / max_pd_trait), so
# the result reads directly against the FRic/occbin surrogacy. Ceiling = greedy max dendrogram FD.
# Reuses tree_branch_context() / endemism_captured_curve() / greedy_area_pd() (weight_by_range=FALSE
# gives plain branch lengths = FD, not the range-weighted endemism).

library(ape); library(Matrix)

#' Dendrogram-FD surrogacy for ONE replicate (in memory).
#' @return 1-row data.frame(surrogacy_time_for_fd, surrogacy_trait_for_fd, + AUCs).
dendro_fd_surrogacy_one <- function(cbs, time_tree, trait_tree, traits_reduced,
                                    pct_iter = c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5),
                                    max_area_frac = 0.5, dendro_method = "average", seed = 1L){
  source("R/greedy_area_pd.R"); source("R/get_aucs.R")
  source("R/spatial_endemism.R"); source("R/endemism_surrogacy.R")

  traits_reduced <- traits_reduced[intersect(cbs$species, rownames(traits_reduced)), , drop = FALSE]
  fdend  <- functional_dendrogram(traits_reduced, method = dendro_method)
  fd_ctx <- tree_branch_context(fdend, cbs, weight_by_range = FALSE)   # plain branch lengths = FD
  n_cells <- cbs$n_cells

  # star tree: greedy max-PD on it = greedy max-RICHNESS baseline (tests the richness confound)
  star <- ape::stree(cbs$n_species, type = "star")
  star$tip.label <- cbs$species; star$edge.length <- rep(1, nrow(star$edge))

  set.seed(seed)
  orders <- list(
    random        = sample(seq_len(n_cells), floor(max_area_frac * n_cells)),
    max_pd_time   = greedy_area_pd(time_tree,  cbs, max_area_frac = max_area_frac)$order,
    max_pd_trait  = greedy_area_pd(trait_tree, cbs, max_area_frac = max_area_frac)$order,
    max_richness  = greedy_area_pd(star,       cbs, max_area_frac = max_area_frac)$order,
    max_fd_dendro = greedy_area_pd(fdend,      cbs, max_area_frac = max_area_frac)$order
  )
  auc <- sapply(orders, function(o){
    crv <- endemism_captured_curve(o, fd_ctx, pct_iter, n_cells)
    .trapz_auc(crv$area_frac, crv$captured_frac)
  })
  denom <- auc["max_fd_dendro"] - auc["random"]
  data.frame(
    surrogacy_time_for_fd     = unname((auc["max_pd_time"]  - auc["random"]) / denom),
    surrogacy_trait_for_fd    = unname((auc["max_pd_trait"] - auc["random"]) / denom),
    surrogacy_richness_for_fd = unname((auc["max_richness"] - auc["random"]) / denom),
    auc_random = unname(auc["random"]), auc_pd_time = unname(auc["max_pd_time"]),
    auc_pd_trait = unname(auc["max_pd_trait"]), auc_richness = unname(auc["max_richness"]),
    auc_fd = unname(auc["max_fd_dendro"])
  )
}

#' Full dendrogram-FD surrogacy driver over replicates (parallel, per-rep rds cache for resume).
calc_area_dendro_fd_surrogacy <- function(occurrence_folder, time_trees, trait_tree_dir, trait_dir,
                                          output_dir, pca_axes = NULL,
                                          pct_iter = c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5),
                                          max_area_frac = 0.5, min_coverage = 0.01,
                                          n_reps = NULL, ncores = 2, seed_base = 2000L, overwrite = FALSE){
  library(parallel); library(foreach); library(doParallel)
  source("R/build_cbs.R"); source("R/reduce_traits_pca.R")

  if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
  trait_files <- list.files(trait_dir, pattern = ".rds", full.names = TRUE)
  trait_trees <- list.files(trait_tree_dir, pattern = ".tre", full.names = TRUE)
  trait_files <- trait_files[order(readr::parse_number(basename(trait_files)))]
  trait_trees <- trait_trees[order(readr::parse_number(basename(trait_trees)))]
  if(!is.null(n_reps)){ trait_files <- utils::head(trait_files, n_reps); trait_trees <- utils::head(trait_trees, n_reps) }
  time_trees <- readRDS(time_trees)

  tip_ref <- read.tree(trait_trees[1])$tip.label
  cbs <- build_cbs(occurrence_folder, tree_tips = tip_ref, min_coverage = min_coverage)

  tasks <- lapply(seq_along(trait_files), function(f){
    it <- readr::parse_number(basename(trait_files[f]))
    list(iter = it, trait_file = trait_files[f], trait_tree_file = trait_trees[f], time_tree = time_trees[[it]])
  })
  rm(time_trees)

  cl <- makePSOCKcluster(ncores); registerDoParallel(cl)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`

  foreach(task = tasks, .packages = c("ape","Matrix")) %dopar% {
    source("R/dendro_fd_surrogacy.R"); source("R/spatial_endemism.R")
    source("R/build_cbs.R"); source("R/reduce_traits_pca.R")
    out_f <- file.path(output_dir, paste0("dendrofd_rep", task$iter, ".rds"))
    if(file.exists(out_f) && !overwrite) return(invisible(NULL))
    traits <- readRDS(task$trait_file)
    traits <- if(!is.null(pca_axes)) reduce_traits_pca(traits, n_axes = pca_axes) else traits
    row <- dendro_fd_surrogacy_one(cbs, task$time_tree, read.tree(task$trait_tree_file), traits,
                                   pct_iter = pct_iter, max_area_frac = max_area_frac,
                                   seed = seed_base + task$iter)
    row$iteration <- task$iter
    saveRDS(row, out_f)
    invisible(NULL)
  }

  files  <- list.files(output_dir, pattern = "^dendrofd_rep.*\\.rds$", full.names = TRUE)
  scores <- do.call(rbind, lapply(files, readRDS))
  data.frame(metric = "fd_dendro", n_replicates = nrow(scores),
             mean_surrogacy_time     = mean(scores$surrogacy_time_for_fd,     na.rm = TRUE),
             mean_surrogacy_trait    = mean(scores$surrogacy_trait_for_fd,    na.rm = TRUE),
             mean_surrogacy_richness = mean(scores$surrogacy_richness_for_fd, na.rm = TRUE),
             pct_trait_better_than_time     = mean(scores$surrogacy_trait_for_fd > scores$surrogacy_time_for_fd,     na.rm = TRUE) * 100,
             pct_trait_better_than_richness = mean(scores$surrogacy_trait_for_fd > scores$surrogacy_richness_for_fd, na.rm = TRUE) * 100)
}

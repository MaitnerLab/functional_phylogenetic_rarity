# Endemism surrogacy for the area-based analysis (script 11).
#
# The functional/FRic surrogacy asks: does prioritising cells by PD capture the AMOUNT of function?
# This asks the endemism analogue: does prioritising cells by PHYLOGENETIC ENDEMISM (PE) capture
# FUNCTIONAL ENDEMISM (FE)? PE and FE are the same range-weighted branch quantity (sum over
# branches present of L_b / R_b) computed on a tree vs a trait dendrogram (Rosauer et al. 2009;
# Skeels & Yaxley 2023). "Captured by a set of cells" = weighted branch REPRESENTATION: each branch
# counts once, weighted by its endemism L_b/R_b (protecting an endemic branch once secures it).
#
# Orders compared (all measured against the FE target):
#   random, max_pe_time  (greedy PE on the time-scaled tree),
#           max_pe_trait (greedy PE on the trait-scaled tree),
#           max_fe        (greedy FE on the trait dendrogram = the ceiling).
# surrogacy = (AUC_maxPE - AUC_random) / (AUC_maxFE - AUC_random), per tree (time / trait).
#
# Reuses greedy_area_pd(weight_by_range = TRUE) for the endemism-greedy orders.

library(ape)
library(Matrix)

#' Per-cell edge sets and (range-weighted) edge weights for a tree aligned to cbs.
#' @return list(cell_edges, edge_w, n_edge, total) where total = sum of edge weights (the max
#'   representable value = every branch captured).
tree_branch_context <- function(tree, cbs, weight_by_range = TRUE){
  tree <- ape::drop.tip(tree, setdiff(tree$tip.label, cbs$species))
  tip_of_species <- match(cbs$species, tree$tip.label)
  n_node <- max(tree$edge); n_edge <- nrow(tree$edge)
  edge_len <- tree$edge.length

  parent <- integer(n_node); edge_id <- integer(n_node)
  parent[tree$edge[, 2]]  <- tree$edge[, 1]
  edge_id[tree$edge[, 2]] <- seq_len(n_edge)

  tip_edges <- vector("list", length(tree$tip.label))
  for(t in seq_along(tree$tip.label)){
    e <- integer(0); node <- t
    while(parent[node] != 0){ e <- c(e, edge_id[node]); node <- parent[node] }
    tip_edges[[t]] <- e
  }
  cell_edges <- lapply(cbs_cell_species(cbs), function(sp)
    sort(unique(unlist(tip_edges[tip_of_species[sp]], use.names = FALSE))))

  w <- edge_len
  if(weight_by_range){
    R <- tabulate(unlist(cell_edges, use.names = FALSE), nbins = n_edge)
    R[R == 0L] <- 1L
    w <- edge_len / R
  }
  list(cell_edges = cell_edges, edge_w = w, n_edge = n_edge, total = sum(w))
}

#' Cumulative weighted branch coverage (endemism captured) along a cell order, at area breakpoints.
#' `ctx` is the TARGET tree's context (e.g. the functional dendrogram for FE).
endemism_captured_curve <- function(order, ctx, pct_iter, n_cells){
  n_at <- pmin(pmax(round(pct_iter * n_cells), 1L), length(order))
  covered <- logical(ctx$n_edge); cur <- 0; bp <- 1L
  cap <- rep(NA_real_, length(pct_iter))
  for(step in seq_along(order)){
    e   <- ctx$cell_edges[[order[step]]]
    new <- e[!covered[e]]
    if(length(new)){ covered[new] <- TRUE; cur <- cur + sum(ctx$edge_w[new]) }
    while(bp <= length(n_at) && step == n_at[bp]){ cap[bp] <- cur; bp <- bp + 1L }
    if(bp > length(n_at)) break
  }
  data.frame(area_frac = n_at / n_cells, captured = cap,
             captured_frac = cap / ctx$total, n_cells = n_at)
}

#' Endemism surrogacy for ONE replicate (in memory, no I/O).
#' @param time_tree,trait_tree phylo objects (aligned or a superset of cbs$species).
#' @param traits_reduced Reduced trait axes (rows = species, aligned to cbs inside).
#' @return list(scores = 1-row data.frame, curves = list of the four FE-captured curves).
endemism_surrogacy_one <- function(cbs, time_tree, trait_tree, traits_reduced,
                                    pct_iter = c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5),
                                    max_area_frac = 0.5, seed = NULL){
  source("R/greedy_area_pd.R")
  source("R/get_aucs.R")

  traits_reduced <- traits_reduced[intersect(cbs$species, rownames(traits_reduced)), , drop = FALSE]
  fdend <- functional_dendrogram(traits_reduced)          # from R/spatial_endemism.R

  # TARGET context: functional endemism on the trait dendrogram
  fe_ctx <- tree_branch_context(fdend, cbs, weight_by_range = TRUE)

  # cell orders
  if(!is.null(seed)) set.seed(seed)
  n_take <- floor(max_area_frac * cbs$n_cells)
  orders <- list(
    random       = sample(seq_len(cbs$n_cells), n_take),
    max_pe_time  = greedy_area_pd(time_tree,  cbs, weight_by_range = TRUE, max_area_frac = max_area_frac)$order,
    max_pe_trait = greedy_area_pd(trait_tree, cbs, weight_by_range = TRUE, max_area_frac = max_area_frac)$order,
    max_fe       = greedy_area_pd(fdend,      cbs, weight_by_range = TRUE, max_area_frac = max_area_frac)$order
  )

  # FE captured along each order, and its AUC over area
  auc <- sapply(orders, function(o){
    crv <- endemism_captured_curve(o, fe_ctx, pct_iter, cbs$n_cells)
    .trapz_auc(crv$area_frac, crv$captured_frac)
  })
  denom <- auc["max_fe"] - auc["random"]
  data.frame(
    surrogacy_time_for_fe  = unname((auc["max_pe_time"]  - auc["random"]) / denom),
    surrogacy_trait_for_fe = unname((auc["max_pe_trait"] - auc["random"]) / denom),
    auc_random = unname(auc["random"]), auc_pe_time = unname(auc["max_pe_time"]),
    auc_pe_trait = unname(auc["max_pe_trait"]), auc_fe = unname(auc["max_fe"])
  )
}

#' Endemism surrogacy for ONE replicate, two framings, each with a RICHNESS baseline ordering.
#'   hotspot     - rank cells by per-cell endemism (time / trait) or per-cell species richness;
#'                 accumulate per-cell functional-endemism VALUE; ceiling = rank cells by FE.
#'   representation - greedy max-PD (time / trait) or greedy max-RICHNESS (star tree); functional-
#'                 endemism REPRESENTATION (weighted branch coverage) as the target; ceiling = greedy FE.
#' The richness baseline tests whether an apparent "time wins" is really a species-richness effect
#' (time-scaled PD is richness-correlated; representation/richness metrics are terminal-branch-like).
#' @return 1-row data.frame: hot_{time,trait,rich}, rep_{time,trait,rich}.
endemism_surrogacy_one_all <- function(cbs, time_tree, trait_tree, traits_reduced,
                                       pct_iter = c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5),
                                       max_area_frac = 0.5, seed = 1L){
  source("R/greedy_area_pd.R"); source("R/get_aucs.R"); source("R/spatial_endemism.R")

  traits_reduced <- traits_reduced[intersect(cbs$species, rownames(traits_reduced)), , drop = FALSE]
  fdend  <- functional_dendrogram(traits_reduced)
  fe_ctx <- tree_branch_context(fdend, cbs, weight_by_range = TRUE)   # representation target
  n_cells <- cbs$n_cells
  set.seed(seed); rnd <- sample(seq_len(n_cells), floor(max_area_frac * n_cells))

  # star tree: greedy max-PD on it = greedy max-RICHNESS (fast lazy greedy)
  star <- ape::stree(cbs$n_species, type = "star")
  star$tip.label <- cbs$species; star$edge.length <- rep(1, nrow(star$edge))

  # ---- hotspot: per-cell scores + additive FE-value accumulation ----
  pe_time   <- phylo_endemism_cells(time_tree,  cbs)
  pe_trait  <- phylo_endemism_cells(trait_tree, cbs)
  fe_cell   <- phylo_endemism_cells(fdend,      cbs)                   # per-cell FE value
  rich_cell <- Matrix::rowSums(cbs$matrix)                             # species per cell
  tot_fe    <- sum(fe_cell)
  accum <- function(pos_order){
    n_at <- pmin(pmax(round(pct_iter * n_cells), 1L), length(pos_order))
    cs <- cumsum(fe_cell[pos_order]); .trapz_auc(n_at / n_cells, cs[n_at] / tot_fe)
  }
  ro <- function(x) order(x, decreasing = TRUE)
  aH_rnd <- accum(rnd); dH <- accum(ro(fe_cell)) - aH_rnd

  # ---- representation: greedy orders, FE-representation target ----
  aucfe <- function(o){ crv <- endemism_captured_curve(o, fe_ctx, pct_iter, n_cells)
                        .trapz_auc(crv$area_frac, crv$captured_frac) }
  o_pd_time  <- greedy_area_pd(time_tree,  cbs, max_area_frac = max_area_frac)$order
  o_pd_trait <- greedy_area_pd(trait_tree, cbs, max_area_frac = max_area_frac)$order
  o_rich     <- greedy_area_pd(star,       cbs, max_area_frac = max_area_frac)$order
  o_fe       <- greedy_area_pd(fdend, cbs, weight_by_range = TRUE, max_area_frac = max_area_frac)$order
  aR <- aucfe(rnd); dR <- aucfe(o_fe) - aR

  data.frame(
    hot_time = (accum(ro(pe_time))  - aH_rnd) / dH, hot_trait = (accum(ro(pe_trait)) - aH_rnd) / dH,
    hot_rich = (accum(ro(rich_cell))- aH_rnd) / dH,
    rep_time = (aucfe(o_pd_time)    - aR) / dR,     rep_trait = (aucfe(o_pd_trait)   - aR) / dR,
    rep_rich = (aucfe(o_rich)       - aR) / dR
  )
}

#' Full endemism-surrogacy driver over replicates (parallel, per-rep rds cache for resume).
#' @return list(scores = per-rep rows, summary = means across reps for each framing).
calc_area_endemism_surrogacy <- function(occurrence_folder, time_trees, trait_tree_dir, trait_dir,
                                         output_dir, pca_axes = NULL,
                                         pct_iter = c(0.0002,0.0005,0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.25,0.5),
                                         max_area_frac = 0.5, min_coverage = 0.01,
                                         n_reps = NULL, ncores = 2, seed_base = 1000L, overwrite = FALSE){
  library(parallel); library(foreach); library(doParallel)
  source("R/build_cbs.R"); source("R/reduce_traits_pca.R"); source("R/spatial_endemism.R")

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
    source("R/endemism_surrogacy.R"); source("R/spatial_endemism.R")
    source("R/build_cbs.R"); source("R/reduce_traits_pca.R")
    out_f <- file.path(output_dir, paste0("endem_rep", task$iter, ".rds"))
    if(file.exists(out_f) && !overwrite) return(invisible(NULL))
    traits <- readRDS(task$trait_file)
    traits <- if(!is.null(pca_axes)) reduce_traits_pca(traits, n_axes = pca_axes) else traits
    row <- endemism_surrogacy_one_all(cbs, task$time_tree, read.tree(task$trait_tree_file), traits,
                                      pct_iter = pct_iter, max_area_frac = max_area_frac,
                                      seed = seed_base + task$iter)
    row$iteration <- task$iter
    saveRDS(row, out_f)
    invisible(NULL)
  }

  files  <- list.files(output_dir, pattern = "^endem_rep.*\\.rds$", full.names = TRUE)
  scores <- do.call(rbind, lapply(files, readRDS))
  summary <- data.frame(
    framing = c("hotspot","representation"),
    mean_time  = c(mean(scores$hot_time),  mean(scores$rep_time)),
    mean_trait = c(mean(scores$hot_trait), mean(scores$rep_trait)),
    mean_richness = c(mean(scores$hot_rich), mean(scores$rep_rich)),
    pct_trait_gt_time = c(mean(scores$hot_trait > scores$hot_time),
                          mean(scores$rep_trait > scores$rep_time)) * 100,
    pct_trait_gt_richness = c(mean(scores$hot_trait > scores$hot_rich),
                              mean(scores$rep_trait > scores$rep_rich)) * 100,
    n_reps = nrow(scores)
  )
  list(scores = scores, summary = summary)
}

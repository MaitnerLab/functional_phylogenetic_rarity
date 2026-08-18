# Functional-diversity coverage metrics for area-based surrogacy (script 11).
#
# Three metrics of "how much functional diversity a protected species set captures", reported
# together so we can compare (and decide which go to the main text vs SI):
#   fric   - convex-hull volume (FRic). Mazel-comparable, but set by the VERTICES only, so it
#            saturates once the extreme species are captured (ignores the interior).
#   occbin - occupied-bin richness: discretise the reduced trait space into a grid and count
#            occupied boxes. Rewards FILLING the interior (an interior species in an empty box
#            adds one). Resolution (occbin_bins per axis) is a choice.
#   repcov - functional-representation coverage: fraction of ALL species that have a protected
#            species within epsilon in reduced trait space. Conservation-native (are interior
#            species' functional roles secured?). epsilon (repcov_epsilon) is a choice.
#
# make_metric_context() precomputes each metric's structures from the (reduced) traits;
# area_metrics_curve() walks a cell order once and returns all three metric values vs area;
# metric_incidence() builds the cells x targets matrix that greedy_area_coverage() maximises
# to get each metric's CEILING order.
#
# NOTE (repcov at scale): the epsilon neighbourhood is currently built with a full distance
# matrix (as.matrix(dist)), which is ~260 MB at ~5,700 species. TODO before the real run:
# switch to a fixed-radius neighbour search (dbscan::frNN or RANN::nn2 radius) to cap memory.

library(Matrix)
library(geometry)
library(FNN)
source("R/robust_convhulln.R")
source("R/build_cbs.R") # cbs_cell_species()

# Symmetric within-epsilon adjacency (sparse) of the rows of `pts`, computed BLOCK-WISE so
# peak memory is block x n, not the n x n dense distance matrix. adj[i, j] = 1 iff the squared
# distance <= eps^2 (includes self). Used by the repcov metric.
build_eps_adj <- function(pts, eps, block = 512L){
  n   <- nrow(pts)
  a2  <- rowSums(pts^2)
  tol <- 1e-9 * max(a2, 1)
  eps2 <- eps^2 + tol
  Ii <- Jj <- vector("list", ceiling(n / block)); k <- 0L
  for(start in seq(1L, n, by = block)){
    idx <- start:min(start + block - 1L, n)
    # squared distances from this block to all points: a2[idx] (down rows) + a2 (across cols) - 2 B A'
    d2 <- sweep(-2 * (pts[idx, , drop = FALSE] %*% t(pts)) + a2[idx], 2, a2, "+")
    hits <- which(d2 <= eps2, arr.ind = TRUE)  # (local row, col)
    k <- k + 1L
    Ii[[k]] <- idx[hits[, 1]]; Jj[[k]] <- hits[, 2]
  }
  Matrix::sparseMatrix(i = unlist(Ii), j = unlist(Jj), x = 1, dims = c(n, n))
}

#' @param metrics Which metrics' structures to build (only these are computed, so e.g. repcov's
#'   distance matrix is skipped when repcov is not requested).
#' @param occbin_bins Bins per axis for the occupied-bin grid (default 4; in high-D use few).
#' @param repcov_epsilon Trait-distance radius for "represented"; NULL -> median nearest-
#'   neighbour distance * repcov_nn_factor.
make_metric_context <- function(traits_reduced,
                                metrics = c("fric","occbin","repcov"),
                                occbin_bins = 4,
                                repcov_epsilon = NULL,
                                repcov_nn_factor = 3){

  d <- ncol(traits_reduced); n <- nrow(traits_reduced)
  ctx <- list(d = d, n = n)

  # FRic: global hull vertices
  if("fric" %in% metrics){
    gch <- tryCatch(geometry::convhulln(traits_reduced, options = "FA"),
                    error = function(e) NULL, warning = function(w) NULL)
    ctx$Vg <- if(is.null(gch)) seq_len(n) else sort(unique(as.vector(gch$hull)))
  }

  # occbin: assign each species to a box on an occbin_bins^d grid over the axis ranges
  if("occbin" %in% metrics){
    box_idx <- vapply(seq_len(d), function(k){
      rng <- range(traits_reduced[, k])
      br  <- seq(rng[1], rng[2], length.out = occbin_bins + 1)
      as.integer(cut(traits_reduced[, k], breaks = br, include.lowest = TRUE, labels = FALSE))
    }, integer(n))
    ctx$box_id  <- as.integer(factor(apply(box_idx, 1, paste, collapse = "_")))
    ctx$n_boxes <- max(ctx$box_id)
  }

  # repcov: symmetric within-epsilon species adjacency (sparse), built block-wise so memory is
  # capped at block x n rather than the n x n dense distance matrix (~260 MB at 5,700 species).
  if("repcov" %in% metrics){
    if(is.null(repcov_epsilon)){
      nnd <- FNN::get.knn(traits_reduced, k = 1)$nn.dist[, 1] # nearest-neighbour distance / species
      repcov_epsilon <- stats::median(nnd) * repcov_nn_factor
    }
    ctx$eps     <- repcov_epsilon
    ctx$eps_adj <- build_eps_adj(traits_reduced, repcov_epsilon)
  }

  ctx
}


#' All three metric values along a cell order, at the given area breakpoints. One walk.
#' @return data.frame(area_frac, fric, occbin, repcov, n_cells).
area_metrics_curve <- function(order, cbs, traits_reduced, ctx, pct_iter_area){

  traits_reduced <- traits_reduced[cbs$species, , drop = FALSE]
  d <- ncol(traits_reduced)
  cell_species <- cbs_cell_species(cbs)
  n_cells <- cbs$n_cells
  n_at <- pmin(pmax(round(pct_iter_area * n_cells), 1L), length(order))

  do_occ <- !is.null(ctx$box_id)   # only if occbin structures were built
  do_rep <- !is.null(ctx$eps_adj)  # only if repcov structures were built

  covered      <- logical(cbs$n_species)
  occupied_box <- if(do_occ) logical(ctx$n_boxes) else NULL
  represented  <- if(do_rep) logical(cbs$n_species) else NULL
  cur_V   <- integer(0)  # current FRic hull-vertex species (tracked incrementally)
  cur_vol <- 0
  H_cur   <- NULL        # plain hull of cur_V, for interior-point pruning
  fric <- occ <- rep_ <- rep(NA_real_, length(pct_iter_area))
  bp <- 1L

  for(step in seq_along(order)){
    sp_c   <- cell_species[[order[step]]]
    new_sp <- sp_c[!covered[sp_c]]
    if(length(new_sp)){
      covered[new_sp] <- TRUE
      if(do_occ) occupied_box[ctx$box_id[new_sp]] <- TRUE
      # eps_adj is symmetric; use COLUMN access (fast on a column-compressed sparse matrix)
      if(do_rep) represented[which(Matrix::rowSums(ctx$eps_adj[, new_sp, drop = FALSE]) > 0)] <- TRUE
      # incremental FRic: only species OUTSIDE the current hull can change the volume, so prune
      # interior new species (inhulln) and only recompute the hull (on vertices + exterior new
      # species) when something actually extends it. hull(covered) == hull(cur_V + exterior new).
      ext <- new_sp
      if(!is.null(H_cur)){
        inside <- tryCatch(geometry::inhulln(H_cur, traits_reduced[new_sp, , drop = FALSE]),
                           error = function(e) rep(FALSE, length(new_sp)))
        ext <- new_sp[!inside]
      }
      if(length(ext)){
        cand <- c(cur_V, ext)
        if(length(cand) >= d + 1){
          ch <- tryCatch(geometry::convhulln(traits_reduced[cand, , drop = FALSE], options = "FA"),
                         error = function(e) NULL, warning = function(w) NULL)
          if(!is.null(ch)){
            cur_V   <- cand[unique(as.vector(ch$hull))]
            cur_vol <- ch$vol
            H_cur   <- tryCatch(geometry::convhulln(traits_reduced[cur_V, , drop = FALSE]),
                                error = function(e) NULL, warning = function(w) NULL)
          } else cur_V <- cand
        } else cur_V <- cand
      }
    }
    while(bp <= length(n_at) && step == n_at[bp]){
      fric[bp] <- cur_vol
      if(do_occ) occ[bp]  <- sum(occupied_box)
      if(do_rep) rep_[bp] <- sum(represented) / cbs$n_species
      bp <- bp + 1L
    }
    if(bp > length(n_at)) break
  }

  data.frame(area_frac = n_at / n_cells, fric = fric, occbin = occ, repcov = rep_, n_cells = n_at)
}


#' Cells x targets incidence for a metric's CEILING (fed to greedy_area_coverage).
metric_incidence <- function(metric, cbs, ctx){
  if(metric == "fric"){
    cbs$matrix[, ctx$Vg, drop = FALSE]                         # targets = hull vertices
  } else if(metric == "occbin"){
    B <- Matrix::sparseMatrix(i = seq_len(cbs$n_species), j = ctx$box_id,
                              x = 1, dims = c(cbs$n_species, ctx$n_boxes))
    (cbs$matrix %*% B) > 0                                     # targets = occupied boxes
  } else if(metric == "repcov"){
    (cbs$matrix %*% ctx$eps_adj) > 0                            # targets = species (within eps)
  } else stop("unknown metric: ", metric)
}

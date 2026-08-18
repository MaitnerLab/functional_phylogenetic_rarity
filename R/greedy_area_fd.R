# Greedy selection of grid cells that maximise functional diversity (convex-hull volume) -
# the FD ceiling for area-level surrogacy (script 11).
#
# The exact marginal-gain greedy (recompute hull(covered u cell) for every cell each step) is
# intractable at ~13,000 cells (~90 min/replicate; see notes.Rmd prototype). This uses the key
# fact that FRic (convex-hull volume) is determined entirely by the hull VERTICES: in a reduced
# 2-3 D space only a few dozen species (~55 in a 3-D prototype) sit on the GLOBAL hull and
# define the maximum FD. Reaching maximum FD is therefore a matter of covering those vertex
# species as fast as possible. We do a max-coverage greedy over the global hull vertices:
#   * candidates each step are only cells containing an UNCOVERED global-vertex species,
#   * each candidate is scored by the volume its uncovered vertices add to the current
#     vertex hull (tiny hulls of <= ~55 points -> fast),
#   * once all global vertices are covered, maximum FD is reached (fill the rest of the area).
# This runs in ~0.3 s at 13,000 cells and reaches 100% of max FD. It is a heuristic ceiling
# (fastest path to maximum FRic, prioritising extreme species) but attains the true maximum.
#
# The authoritative FD-vs-area response for surrogacy is recomputed exactly for every order by
# area_fd_curve(); the fd_curve returned here (hull of covered global vertices) is diagnostic.
#
#' @param traits_reduced Trait matrix (rownames = species), already reduced/aligned as desired
#'   (reduce_traits_pca upstream for unique traits); reordered here to cbs$species.
#' @param cbs Output of build_cbs().
#' @param locked_cells Integer indices (into cbs$cells) to lock in first (e.g. protected-area
#'   cells); the FD they capture (exact hull of their species) is the currently-protected baseline.
#' @param max_area_frac Stop once this fraction of cells (= land area) is selected.
#' @param fill_remaining If TRUE, once all global vertices are covered (max FD reached), append
#'   remaining cells up to max_area_frac so the order spans the requested area (flat FD tail).
#' @param verbose Print progress.
#' @return list(order, fd_curve, n_locked, baseline_fd, n_global_vertices, max_fd).

library(geometry)
source("R/robust_convhulln.R")
source("R/build_cbs.R") # for cbs_cell_species()

greedy_area_fd <- function(traits_reduced,
                           cbs,
                           locked_cells = NULL,
                           max_area_frac = 1,
                           fill_remaining = TRUE,
                           verbose = FALSE){

  traits_reduced <- traits_reduced[cbs$species, , drop = FALSE]
  d <- ncol(traits_reduced)
  cell_species <- cbs_cell_species(cbs)
  n_cells   <- cbs$n_cells
  max_cells <- floor(max_area_frac * n_cells)

  vol_of <- function(sp_idx){
    if(length(sp_idx) < d + 1) return(0)
    robust_convhulln(traits_reduced[sp_idx, , drop = FALSE])
  }

  # global hull vertices: the species that define maximum FD
  gch <- tryCatch(geometry::convhulln(traits_reduced, options = "FA"),
                  error = function(e) NULL, warning = function(w) NULL)
  Vg <- if(is.null(gch)) seq_len(cbs$n_species) else sort(unique(as.vector(gch$hull)))
  max_fd <- if(is.null(gch)) vol_of(seq_len(cbs$n_species)) else gch$vol

  # small cells x global-vertices submatrix drives the (vectorised) max-coverage selection:
  # each step picks the cell covering the most UNCOVERED global vertices. This is O(|Vg|)
  # columns and needs no per-candidate hull, so it is fast; FD is tracked with one tiny hull
  # (<= |Vg| points) per step.
  VgMat <- cbs$matrix[, Vg, drop = FALSE]

  covered <- logical(cbs$n_species)
  selected <- logical(n_cells)
  order   <- integer(0)
  fd_cum  <- numeric(0)
  cur_vol <- 0

  # lock in protected-area cells first (baseline = exact hull of their species)
  n_locked <- 0L
  if(!is.null(locked_cells) && length(locked_cells) > 0){
    for(c in locked_cells){ covered[cell_species[[c]]] <- TRUE }
    order    <- as.integer(locked_cells)
    selected[order] <- TRUE
    cur_vol  <- vol_of(Vg[covered[Vg]])
    fd_cum   <- rep(cur_vol, length(order))
    n_locked <- length(locked_cells)
  }
  baseline_fd <- if(n_locked > 0) vol_of(which(covered)) else 0

  repeat {
    if(length(order) >= max_cells) break

    uncov_pos <- which(!covered[Vg])          # positions (in Vg) of uncovered global vertices
    if(length(uncov_pos) == 0){               # maximum FD reached
      if(fill_remaining){
        rem  <- which(!selected)
        take <- rem[seq_len(min(length(rem), max_cells - length(order)))]
        selected[take] <- TRUE
        order  <- c(order, take)
        fd_cum <- c(fd_cum, rep(cur_vol, length(take)))
      }
      break
    }

    # cell covering the most uncovered global vertices (vectorised; no per-candidate hull)
    counts <- Matrix::rowSums(VgMat[, uncov_pos, drop = FALSE])
    counts[selected] <- 0
    if(max(counts) == 0) break               # remaining vertices are unreachable

    c_star <- which.max(counts)
    covered[cell_species[[c_star]]] <- TRUE
    selected[c_star] <- TRUE
    cur_vol <- vol_of(Vg[covered[Vg]])        # one small hull to update FD
    order   <- c(order, c_star)
    fd_cum  <- c(fd_cum, cur_vol)

    if(verbose && length(order) %% 10 == 0){
      message("selected ", length(order), " cells; global vertices covered ",
              sum(covered[Vg]), "/", length(Vg))
    }
  }

  fd_curve <- data.frame(step      = seq_along(order),
                         n_cells   = seq_along(order),
                         area_frac = seq_along(order) / n_cells,
                         fd        = fd_cum)

  list(order             = order,
       fd_curve          = fd_curve,
       n_locked          = n_locked,
       baseline_fd       = baseline_fd,
       n_global_vertices = length(Vg),
       max_fd            = max_fd)
}

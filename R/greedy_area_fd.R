# Complementarity-based greedy selection of grid cells that maximise functional diversity
# (convex-hull volume) - the FD ceiling for area-level surrogacy (script 12). DRAFT - not
# yet tested on real data, and the COMPUTE RISK of this analysis: prototype on one replicate
# and time it before the full run.
#
# At each step it adds the cell whose species most increase the convex-hull volume of the
# accumulated species (marginal FD gain). Deterministic greedy (no penalty envelope), per the
# design decision - exact marginal gain is computable because the hull is in the PCA-reduced
# space (unique traits) or the raw 2-D space (shared traits).
#
# The hull is intractable in high dimensions, so this MUST be given already-reduced traits
# for the unique-trait runs (reduce_traits_pca upstream). Speed relies on:
#   * low dimensionality (reduced space) -> cheap individual hulls,
#   * interior-point pruning (a cell can only grow the hull if it has a species OUTSIDE the
#     current hull; test with geometry::inhulln and skip the rest),
#   * early plateau (a few complementary cells capture most species).
# If still too slow, fallbacks (see notes.Rmd): coarsen resolution, cap max_area_frac,
# subsample candidate cells, or switch to a cheaper centroid-distance selection proxy.
#
#' @param traits_reduced Trait matrix (rownames = species), already reduced/aligned as desired;
#'   reordered here to cbs$species. Keep dimensionality low (<= ~3-4) for tractability.
#' @param cbs Output of build_cbs().
#' @param locked_cells Integer indices (into cbs$cells) to lock in first (e.g. protected-area
#'   cells); the FD they capture is returned as a currently-protected baseline.
#' @param max_area_frac Stop once this fraction of cells (= land area) is selected.
#' @param prune If TRUE, skip cells whose new species are all inside the current hull.
#' @param fill_remaining If TRUE, once no cell adds FD, append remaining cells up to
#'   max_area_frac so the order spans the requested area (flat tail).
#' @param verbose Print progress.
#' @return list(order, fd_curve, n_locked, baseline_fd). NOTE: fd_curve here is per-step and
#'   for diagnostics; the surrogacy response is recomputed for every order at common
#'   breakpoints by area_fd_curve().

library(geometry)
source("R/robust_convhulln.R")
source("R/build_cbs.R") # for cbs_cell_species()

greedy_area_fd <- function(traits_reduced,
                           cbs,
                           locked_cells = NULL,
                           max_area_frac = 1,
                           prune = TRUE,
                           fill_remaining = TRUE,
                           verbose = FALSE){

  traits_reduced <- traits_reduced[cbs$species, , drop = FALSE]
  d <- ncol(traits_reduced)
  cell_species <- cbs_cell_species(cbs)
  n_cells   <- cbs$n_cells
  max_cells <- floor(max_area_frac * n_cells)

  hull_vol <- function(sp_idx){
    if(length(sp_idx) < d + 1) return(0)
    robust_convhulln(traits_reduced[sp_idx, , drop = FALSE])
  }

  covered <- logical(cbs$n_species)
  order   <- integer(0)
  fd_cum  <- numeric(0)

  # lock in protected-area cells first (define the currently-protected FD baseline)
  n_locked <- 0L
  if(!is.null(locked_cells) && length(locked_cells) > 0){
    for(c in locked_cells){ covered[cell_species[[c]]] <- TRUE }
    order  <- as.integer(locked_cells)
    fd_cum <- rep(hull_vol(which(covered)), length(order))
    n_locked <- length(locked_cells)
  }
  baseline_fd <- if(n_locked > 0) hull_vol(which(covered)) else 0
  cur_vol   <- if(length(fd_cum) > 0) fd_cum[length(fd_cum)] else 0
  remaining <- setdiff(seq_len(n_cells), order)

  repeat {
    if(length(order) >= max_cells || length(remaining) == 0) break

    cur_sp <- which(covered)

    # current hull object for interior-point pruning (needs >= d+1 points)
    H <- NULL
    if(prune && length(cur_sp) >= d + 1){
      H <- tryCatch(geometry::convhulln(traits_reduced[cur_sp, , drop = FALSE]),
                    error = function(e) NULL, warning = function(w) NULL)
    }

    gains <- numeric(length(remaining))
    for(k in seq_along(remaining)){
      sp_c   <- cell_species[[remaining[k]]]
      new_sp <- sp_c[!covered[sp_c]]
      if(length(new_sp) == 0){ gains[k] <- 0; next }
      if(!is.null(H)){
        inside <- tryCatch(geometry::inhulln(H, traits_reduced[new_sp, , drop = FALSE]),
                           error = function(e) rep(FALSE, length(new_sp)))
        if(all(inside)){ gains[k] <- 0; next } # only interior species -> no volume gain
      }
      gains[k] <- hull_vol(c(cur_sp, new_sp)) - cur_vol
    }

    best <- which.max(gains)
    if(gains[best] <= 0){
      if(fill_remaining){
        take   <- remaining[seq_len(min(length(remaining), max_cells - length(order)))]
        order  <- c(order, take)
        fd_cum <- c(fd_cum, rep(cur_vol, length(take)))
      }
      break
    }

    c_star <- remaining[best]
    covered[cell_species[[c_star]]] <- TRUE
    cur_vol   <- cur_vol + gains[best]
    order     <- c(order, c_star)
    fd_cum    <- c(fd_cum, cur_vol)
    remaining <- remaining[-best]

    if(verbose && length(order) %% 25 == 0){
      message("selected ", length(order), " cells; FD ", signif(cur_vol, 4))
    }
  }

  fd_curve <- data.frame(step      = seq_along(order),
                         n_cells   = seq_along(order),
                         area_frac = seq_along(order) / n_cells,
                         fd        = fd_cum)

  list(order       = order,
       fd_curve    = fd_curve,
       n_locked    = n_locked,
       baseline_fd = baseline_fd)
}

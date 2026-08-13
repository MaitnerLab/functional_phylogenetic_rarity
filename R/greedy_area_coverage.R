# Generic max-coverage greedy over a cells x targets incidence matrix (script 12).
#
# Produces a cell ORDER that covers a target set as fast as possible: each step adds the cell
# covering the most still-uncovered targets. This is the shared engine for every metric's
# CEILING order (the "maximise metric M directly" curve in the surrogacy):
#   FRic                 -> targets = global hull vertices (cells x vertex-species incidence)
#   occupied-bin richness-> targets = occupied trait-space boxes (cells x box incidence)
#   representation cover -> targets = all species (cell covers a target if it holds a species
#                           within epsilon of that target)
# All start from the same locked-in (protected-area) cells, so methods are compared on their
# marginal choices. The metric VALUES along each order are measured separately (area_metric_curve).
#
#' @param incidence Sparse cells x targets matrix (Matrix); incidence[c, t] > 0 iff cell c
#'   covers target t.
#' @param locked_cells Integer cell indices to lock in first (protected areas).
#' @param max_area_frac Stop once this fraction of cells is selected.
#' @param fill_remaining If TRUE, once all targets are covered, append remaining cells up to
#'   max_area_frac so the order spans the requested area.
#' @return list(order, n_locked).

library(Matrix)

greedy_area_coverage <- function(incidence,
                                 locked_cells = NULL,
                                 max_area_frac = 1,
                                 fill_remaining = TRUE){

  n_cells   <- nrow(incidence)
  max_cells <- floor(max_area_frac * n_cells)
  inc_t     <- Matrix::t(incidence)   # targets x cells: fast COLUMN access to a cell's targets

  covered  <- logical(ncol(incidence))
  selected <- logical(n_cells)
  order    <- integer(0)

  if(!is.null(locked_cells) && length(locked_cells) > 0){
    order <- as.integer(locked_cells)
    selected[order] <- TRUE
    covered <- Matrix::rowSums(inc_t[, order, drop = FALSE]) > 0
  }
  n_locked <- length(order)

  repeat {
    if(length(order) >= max_cells) break

    unc <- which(!covered)
    if(length(unc) == 0){                     # all targets covered
      if(fill_remaining){
        rem  <- which(!selected)
        take <- rem[seq_len(min(length(rem), max_cells - length(order)))]
        selected[take] <- TRUE
        order <- c(order, take)
      }
      break
    }

    counts <- Matrix::rowSums(incidence[, unc, drop = FALSE])
    counts[selected] <- 0
    if(max(counts) == 0) break                # remaining targets unreachable

    c_star <- which.max(counts)
    covered[which(inc_t[, c_star] > 0)] <- TRUE   # column access (fast)
    selected[c_star] <- TRUE
    order <- c(order, c_star)
  }

  list(order = order, n_locked = n_locked)
}

# Volume-maximising greedy for the FRic accumulation ceiling.
#
# Only species on the GLOBAL convex hull (its vertices) can ever increase FRic - adding an
# interior species leaves the hull volume unchanged. So the ceiling only needs to select those
# vertex species, and it should add them in the order that grows the volume fastest (so the
# FRic-vs-fraction AUC is a TIGHT ceiling; the plain vertex-cover-by-count greedy adds them in
# an arbitrary order, giving a loose AUC and surrogacy > 1). This restricts the marginal-volume
# greedy to the (few dozen) hull-vertex species, so it is both tight and fast, unlike scoring
# every exterior species each step.
#
#' @param traits_reduced Trait matrix (rownames = species), reduced/aligned as desired.
#' @param cbs Output of build_cbs() (or an identity cbs).
#' @return list(order, n_locked).

library(geometry); library(Matrix)
source("R/robust_convhulln.R"); source("R/build_cbs.R")

greedy_fric_ceiling <- function(traits_reduced, cbs, locked_cells = NULL,
                                max_area_frac = 1, fill_remaining = TRUE){

  traits_reduced <- traits_reduced[cbs$species, , drop = FALSE]
  d <- ncol(traits_reduced)
  cell_species <- cbs_cell_species(cbs)
  n_cells   <- cbs$n_cells
  max_cells <- floor(max_area_frac * n_cells)

  vol_of <- function(idx) if(length(idx) < d + 1) 0 else robust_convhulln(traits_reduced[idx, , drop = FALSE])

  # global hull vertices: the only species that can change FRic
  gch <- tryCatch(geometry::convhulln(traits_reduced, options = "FA"),
                  error = function(e) NULL, warning = function(w) NULL)
  Vg <- if(is.null(gch)) seq_len(cbs$n_species) else sort(unique(as.vector(gch$hull)))

  covered  <- logical(cbs$n_species)
  selected <- logical(n_cells)
  order    <- integer(0)
  cur_vsel <- integer(0)  # selected hull-vertex species so far
  cur_vol  <- 0

  if(!is.null(locked_cells) && length(locked_cells) > 0){
    for(c in locked_cells) covered[cell_species[[c]]] <- TRUE
    order <- as.integer(locked_cells); selected[order] <- TRUE
    cur_vsel <- Vg[covered[Vg]]; cur_vol <- vol_of(cur_vsel)
  }
  n_locked <- length(order)

  repeat {
    if(length(order) >= max_cells) break

    uncov_vg <- Vg[!covered[Vg]]
    if(length(uncov_vg) == 0){                       # all vertices covered -> maximum FRic
      if(fill_remaining){
        rem  <- which(!selected); take <- rem[seq_len(min(length(rem), max_cells - length(order)))]
        selected[take] <- TRUE; order <- c(order, take)
      }
      break
    }

    cand <- which(Matrix::rowSums(cbs$matrix[, uncov_vg, drop = FALSE]) > 0)
    cand <- cand[!selected[cand]]
    if(!length(cand)) break

    # marginal hull volume added by each candidate's uncovered vertex species (small hulls)
    gains <- vapply(cand, function(c){
      nv <- intersect(cell_species[[c]], uncov_vg)
      vol_of(c(cur_vsel, nv)) - cur_vol
    }, numeric(1))

    c_star <- cand[which.max(gains)]
    covered[cell_species[[c_star]]] <- TRUE; selected[c_star] <- TRUE; order <- c(order, c_star)
    cur_vsel <- Vg[covered[Vg]]; cur_vol <- vol_of(cur_vsel)
  }

  list(order = order, n_locked = n_locked)
}

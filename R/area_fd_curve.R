# FD-vs-area accumulation curve for a given cell order (script 11). DRAFT - not yet tested
# on real data.
#
# Given an ordered set of cells (from random / greedy_area_fd / greedy_area_pd), walk down
# the order accumulating species (the union across selected cells) and, at each requested
# area breakpoint, record the functional diversity (convex-hull volume) of the accumulated
# species. Run on ALL four cell orders with the SAME pct_iter_area so the curves share an
# x-axis and their AUCs are comparable (this is the y-response for the area-level surrogacy,
# analogous to how random/max_fd/max_pd all report FD in script 10).
#
# Column order of the output is (area_frac, FD, n_cells) so get_aucs() integrates FD over
# area (its cols 1 and 2), matching the species-level pipeline's AUC convention.
#
#' @param cell_order Integer cell indices (into cbs$cells) in selection order.
#' @param cbs Output of build_cbs().
#' @param traits_reduced Trait matrix (rownames = species) already reduced/aligned as desired
#'   (e.g. via reduce_traits_pca for unique traits); reordered here to cbs$species.
#' @param pct_iter_area Fractions of total area (cells) at which to evaluate FD, ascending
#'   (e.g. c(0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5)).
#' @param output_dir,base_file_name Optional parquet output (as in the species-level curves).
#' @return data.frame(area_frac, FD, n_cells).

source("R/robust_convhulln.R")
source("R/build_cbs.R") # for cbs_cell_species()

area_fd_curve <- function(cell_order,
                          cbs,
                          traits_reduced,
                          pct_iter_area,
                          output_dir = NULL,
                          base_file_name = NULL){

  traits_reduced <- traits_reduced[cbs$species, , drop = FALSE] # align rows to species vocab
  d <- ncol(traits_reduced)
  cell_species <- cbs_cell_species(cbs)
  n_cells <- cbs$n_cells

  # breakpoints, in number of cells (capped to what the order actually spans)
  n_at <- round(pct_iter_area * n_cells)
  n_at <- pmin(pmax(n_at, 1L), length(cell_order))

  covered <- logical(cbs$n_species)
  FD <- rep(NA_real_, length(pct_iter_area))
  bp <- 1L

  for(step in seq_along(cell_order)){

    covered[cell_species[[cell_order[step]]]] <- TRUE

    while(bp <= length(n_at) && step == n_at[bp]){
      sp <- which(covered)
      FD[bp] <- if(length(sp) >= d + 1) robust_convhulln(traits_reduced[sp, , drop = FALSE]) else 0
      bp <- bp + 1L
    }
    if(bp > length(n_at)) break
  }

  out <- data.frame(area_frac = n_at / n_cells,
                    FD        = FD,
                    n_cells   = n_at)

  if(!is.null(base_file_name)){
    arrow::write_parquet(out, file.path(output_dir, paste0(base_file_name, ".gz.parquet")))
  }

  out
}

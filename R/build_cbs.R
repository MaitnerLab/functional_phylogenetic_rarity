# Build a cell x species occurrence matrix for area-based (site-level) surrogacy (script 12).
#
# DRAFT - not yet tested against the real tidy occurrence data. Mirrors the cell-by-species
# construction inside make_diversity_metric_rasters_fast(), but returns a SPARSE matrix
# (Matrix package): thousands of cells x thousands of species is mostly zeros, and the sparse
# form is compact, plugs into community-matrix inputs (PhyloMeasures / fundiversity), and
# supports fast union-of-selected-cells operations for the accumulation curves.
#
#' @param occurrence_folder Tidy occurrence dataset (parquet) with columns species, cell,
#'   layer - e.g. "spatial_data/mammals/mammal_tidy/". Same input used by script 5.
#' @param tree_tips Character vector of phylogeny tip labels (underscores), used to restrict
#'   occurrences to species in the tree. Occurrence names (spaces) are converted to underscores.
#' @param min_coverage Keep a species-in-cell record only where its cell coverage (layer) is
#'   at least this (matches the surrogacy/raster pipelines' default of 0.01).
#' @return A list with:
#'   matrix    - sparse cells x species presence matrix (dgCMatrix; rownames = cell ids,
#'               colnames = species), the canonical CBS,
#'   species   - character vector = column vocabulary (== colnames(matrix)),
#'   cells     - vector = row vocabulary (== rownames(matrix)),
#'   n_cells, n_species.

library(arrow)
library(dplyr)
library(Matrix)

build_cbs <- function(occurrence_folder,
                      tree_tips,
                      min_coverage = 0.01){

  occ <- arrow::open_dataset(occurrence_folder) %>%
    dplyr::filter(layer >= min_coverage) %>%
    dplyr::select(species, cell) %>%
    dplyr::collect()

  occ$species <- gsub(pattern = " ", replacement = "_", x = occ$species)
  occ <- occ[occ$species %in% tree_tips, , drop = FALSE]
  occ <- unique(occ)

  species <- sort(unique(occ$species)) # column vocabulary
  cells   <- sort(unique(occ$cell))    # row vocabulary

  sp_idx   <- match(occ$species, species)
  cell_idx <- match(occ$cell, cells)

  cbs_matrix <- Matrix::sparseMatrix(
    i = cell_idx,
    j = sp_idx,
    x = 1,
    dims = c(length(cells), length(species)),
    dimnames = list(as.character(cells), species)
  )

  list(matrix    = cbs_matrix,
       species   = species,
       cells     = cells,
       n_cells   = length(cells),
       n_species = length(species))
}


#' Per-cell species indices from a build_cbs() object.
#'
#' Convenience accessor used by the area-level greedy: returns a list (length n_cells) of the
#' integer species indices (into cbs$species) present in each cell. Derived from the sparse
#' matrix in one pass via the column-compressed structure of its transpose (fast).
#' @param cbs Output of build_cbs().
#' @return list of integer vectors, one per cell (in the order of cbs$cells).
cbs_cell_species <- function(cbs){
  mt <- Matrix::t(cbs$matrix)              # species x cell, column-compressed by cell
  p  <- mt@p
  ii <- mt@i
  lapply(seq_len(cbs$n_cells), function(j){
    if(p[j + 1L] > p[j]) ii[(p[j] + 1L):p[j + 1L]] + 1L else integer(0)
  })
}

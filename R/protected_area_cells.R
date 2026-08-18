# Derive the set of "protected" grid cells from WDPA polygons, for locking in as the starting
# reserve network in area-based surrogacy (script 11). DRAFT - not yet tested against real
# WDPA data.
#
# Follows the manuscript's approach (protectedplanet.net; Zupan et al. 2014): keep only
# certain IUCN management categories, rasterize onto the SAME template used for the species
# ranges, and call a cell "protected" if at least a coverage threshold of it overlaps a PA.
# Cell numbering matches iucn_to_sparse()/build_cbs() (terra cell indices of template.tif) and
# coverage is computed the same way (rasterize(cover = TRUE, touches = TRUE)).
#
# NOTE (manuscript caveat): the crude 100 km cells OVERESTIMATE protection - a cell counts as
# protected even if only a fraction is. That is acceptable for a relative comparison and for a
# rough currently-protected baseline, but should be stated. The manuscript uses two thresholds
# (1% and 10%); expose `coverage_threshold` so both can be run.
#
#' @param wdpa An sf object of WDPA polygons, or a path readable by sf::st_read.
#' @param template_raster The template SpatRaster (spatial_data/template/template.tif) that
#'   defines the cells (must match the one used to build the occurrence data / cbs).
#' @param iucn_categories WDPA IUCN_CAT values to keep. Default IUCN category I-II
#'   (c("Ia","Ib","II")); broaden if desired (e.g. add "III","IV").
#' @param coverage_threshold A cell is protected if this fraction of it is covered by a PA
#'   (manuscript uses 0.10 and 0.01).
#' @param dissolve If TRUE, union the filtered PAs before rasterizing so overlapping polygons
#'   are not double-counted (more correct; can be slow for many polygons). If FALSE, the
#'   coverage fraction is capped at 1.
#' @param iucn_field Name of the IUCN category field in the WDPA attributes (default "IUCN_CAT").
#' @return data.frame(cell, frac_protected) for cells meeting the threshold, where `cell` is
#'   the terra cell index (matching the `cell` column of the tidy occurrence data / cbs$cells).

library(sf)
library(terra)

protected_area_cells <- function(wdpa,
                                 template_raster,
                                 iucn_categories = c("Ia", "Ib", "II"),
                                 coverage_threshold = 0.10,
                                 dissolve = FALSE,
                                 iucn_field = "IUCN_CAT"){

  if(is.character(wdpa)){ wdpa <- sf::st_read(wdpa, quiet = TRUE) }

  if(!iucn_field %in% names(wdpa)){
    stop("Field '", iucn_field, "' not found in the WDPA attributes; set iucn_field.")
  }

  # keep only the requested IUCN management categories
  wdpa <- wdpa[wdpa[[iucn_field]] %in% iucn_categories, ]
  if(nrow(wdpa) == 0){
    warning("No protected areas matched iucn_categories = ",
            paste(iucn_categories, collapse = ", "))
    return(data.frame(cell = integer(0), frac_protected = numeric(0)))
  }

  # match the template CRS
  if(sf::st_crs(wdpa) != sf::st_crs(template_raster)){
    wdpa <- sf::st_transform(wdpa, crs = sf::st_crs(template_raster))
  }
  if(any(!sf::st_is_valid(wdpa))){ wdpa <- sf::st_make_valid(wdpa) }

  # dissolve overlapping PAs (optional; avoids coverage double-counting)
  if(dissolve){ wdpa <- sf::st_union(wdpa) }

  # fraction of each cell covered by PAs (same convention as iucn_to_sparse ranges)
  cover_rast <- terra::rasterize(terra::vect(wdpa),
                                 template_raster,
                                 cover = TRUE,
                                 touches = TRUE)

  frac <- terra::values(cover_rast)[, 1]
  frac[is.na(frac)] <- 0
  if(!dissolve){ frac <- pmin(frac, 1) } # cap in case overlaps summed > 1

  protected <- which(frac >= coverage_threshold)

  data.frame(cell = protected, frac_protected = frac[protected])
}


#' Map protected terra cell ids to locked-cell indices for a cbs object.
#'
#' The area greedy functions take locked_cells as POSITIONS in cbs$cells, and protected cells
#' with no recorded species (not in cbs$cells) are dropped.
#' @param protected_cells Vector of terra cell ids (e.g. protected_area_cells()$cell).
#' @param cbs Output of build_cbs().
#' @return Integer indices into cbs$cells.
locked_cells_from_pa <- function(protected_cells, cbs){
  idx <- match(protected_cells, cbs$cells)
  sort(idx[!is.na(idx)])
}

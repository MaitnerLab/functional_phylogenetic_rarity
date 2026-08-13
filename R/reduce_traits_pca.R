# Reduce a continuous trait matrix to its leading principal axes for FUNCTIONAL-space
# (convex hull) computation.
#
# Rationale / scope: convex-hull functional richness (FRic) is intractable and unstable in
# high dimensions (facet count grows ~ n^(d/2)); the standard fix in the FD literature, and
# in the surrogacy framework this code follows (Mazel et al. 2018), is to compute the hull
# in a reduced ordination space. This reduction is applied ONLY to the functional-diversity
# computation (hull volume and the greedy FD selection). It is NOT used for the phylogeny /
# ancestral-state reconstruction, so it does not fall under the Uyeda et al. (2015) critique
# of fitting evolutionary models to PC axes.
#
# For all-continuous traits, PCA (prcomp) is equivalent to Euclidean PCoA and is cheap
# (O(n * p^2)); Gower-PCoA is only needed for mixed/categorical traits (not the case here).
#
#' @param traits Numeric trait matrix, species in rows (rownames = species), traits in columns.
#' @param variance_retained Retain the fewest leading axes whose cumulative proportion of
#'   variance reaches this value (Mazel et al. use 0.70).
#' @param min_axes Minimum number of axes to keep (>= 2 so a convex hull is well defined).
#' @return A matrix of PCA scores (species x retained axes), rownames preserved, with
#'   attributes "n_axes" and "variance_explained".
reduce_traits_pca <- function(traits, variance_retained = 0.70, min_axes = 2, n_axes = NULL){

  # traits are already log-transformed and z-scaled upstream, so center only
  pca <- prcomp(traits, center = TRUE, scale. = FALSE)

  cum_var <- cumsum(pca$sdev^2) / sum(pca$sdev^2)

  # n_axes (a fixed number of leading axes) takes precedence over variance_retained. The FD
  # literature favours 3-5 dimensions (Maire et al. 2015; Mammola & Cardoso 2020), so the
  # area/species FD runs pass n_axes = 4.
  k <- if(!is.null(n_axes)) n_axes else which(cum_var >= variance_retained)[1]
  k <- max(k, min_axes)
  k <- min(k, ncol(pca$x))

  reduced <- pca$x[, 1:k, drop = FALSE]
  rownames(reduced) <- rownames(traits)

  attr(reduced, "n_axes") <- k
  attr(reduced, "variance_explained") <- cum_var[k]

  reduced
}

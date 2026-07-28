# Function to avoid convhull errors
#
# Returns the volume of the convex hull of `matrix` (rows = points, cols = dims).
# Qhull emits warnings for near-degenerate (e.g. nearly coplanar) inputs but still
# returns a usable volume, so warnings are muffled and the computed volume is kept.
# A hard error (e.g. fewer points than dimensions + 1, so no hull exists) returns 0,
# which is the correct d-dimensional volume of a lower-dimensional point set.

robust_convhulln <- function(matrix){

  tryCatch(
    expr = withCallingHandlers(
      geometry::convhulln(p = matrix, options = "FA")$vol,
      warning = function(w) invokeRestart("muffleWarning")
    ),
    error = function(e) 0
  )

}

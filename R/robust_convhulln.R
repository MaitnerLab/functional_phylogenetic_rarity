# Function to avoid convhull errors

robust_convhulln <- function(matrix){

  tryCatch(expr = geometry::convhulln(p = matrix,options = "FA")$vol,
           warning = function(w){print("something broke")},
           error = function(e) {0 }
  )
}

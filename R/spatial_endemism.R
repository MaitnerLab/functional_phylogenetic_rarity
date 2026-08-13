# Phylogenetic and functional endemism per grid cell, for the area-based analysis (script 12).
#
# Phylogenetic Endemism (PE, Rosauer et al. 2009): PD with each branch weighted by the inverse of
# its geographic range. PE(cell) = sum over branches present in the cell of L_b / R_b, where L_b is
# the branch length and R_b is the number of cells containing at least one descendant tip of that
# branch. Run on a TIME-scaled tree it gives phylogenetic endemism; run on a TRAIT-scaled tree it
# gives a trait-weighted endemism; run on a functional TRAIT DENDROGRAM it gives Functional
# Endemism (FE, Skeels & Yaxley 2023, the identical formula on trait-space branches).
#
# No dependency on phyloregion: PE is computed directly from the tree and the build_cbs() sparse
# cell-by-species matrix. The branch-by-species membership M (edge b contains species s iff s is on
# the root-to-tip path through b) is very sparse (about n_tips * mean_depth nonzeros).

library(ape)
library(Matrix)

#' Sparse edge-by-tip membership: M[b, s] = 1 iff tip s descends from the child of edge b.
#' Built by walking each tip up to the root and marking every edge on its path.
edge_tip_membership <- function(tree){
  n_tip  <- length(tree$tip.label)
  parent <- tree$edge[, 1]
  child  <- tree$edge[, 2]
  edge_above <- integer(max(tree$edge))    # edge index whose child == node
  edge_above[child] <- seq_along(child)
  parent_of  <- integer(max(tree$edge))
  parent_of[child] <- parent

  Ib <- Is <- vector("list", n_tip)
  for(s in seq_len(n_tip)){
    v <- s; eb <- integer(0)
    while(parent_of[v] != 0L){          # stop at root (no parent)
      e <- edge_above[v]; eb <- c(eb, e); v <- parent_of[v]
    }
    Ib[[s]] <- eb; Is[[s]] <- rep.int(s, length(eb))
  }
  Matrix::sparseMatrix(i = unlist(Ib), j = unlist(Is), x = 1,
                       dims = c(nrow(tree$edge), n_tip))
}

#' Phylogenetic endemism per cell for a tree + build_cbs() object.
#'
#' The tree is pruned to the species in cbs (branches leading only to unrecorded species would have
#' zero range). Species are aligned by name.
#' @param tree An ape phylo (time-scaled, trait-scaled, or a trait dendrogram as.phylo).
#' @param cbs Output of build_cbs() (cells x species sparse matrix + $species/$cells).
#' @return numeric vector of PE, one per cbs cell (named by cell id); also attr "branch_range".
phylo_endemism_cells <- function(tree, cbs){
  keep <- intersect(tree$tip.label, cbs$species)
  if(length(keep) < 2) stop("fewer than 2 shared species between tree and cbs")
  tree <- ape::keep.tip(tree, keep)

  # species x cell incidence (rows aligned to tree tip order)
  C <- Matrix::t(cbs$matrix)                     # species x cells
  C <- C[tree$tip.label, , drop = FALSE]
  C@x[] <- 1                                     # presence (defensive)

  M <- edge_tip_membership(tree)                 # edges x species (tip order)
  B <- (M %*% C) > 0                             # edges x cells: branch present in cell
  R <- Matrix::rowSums(B)                        # branch range (n cells), >0 for all kept branches
  w <- tree$edge.length / R                      # per-branch endemism weight
  pe <- as.numeric(Matrix::crossprod(B, w))      # cells: sum of L_b/R_b over branches present
  names(pe) <- colnames(C)                        # cell ids (columns of the species x cell matrix)
  attr(pe, "branch_range") <- R
  pe
}

#' Functional trait dendrogram (for FE / Petchey-Gaston FD), as an ape phylo.
#' UPGMA on Euclidean distance of the (already reduced) trait axes, the standard trait-dendrogram
#' construction. Traits are aligned/subset to cbs$species by the caller.
functional_dendrogram <- function(traits_reduced, method = "average"){
  d  <- stats::dist(traits_reduced)
  hc <- stats::hclust(d, method = method)
  ape::as.phylo(hc)
}

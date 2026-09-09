# Randomly collapse internal nodes of a rooted, ultrametric tree to a target level of PHYLOGENETIC
# RESOLUTION, preserving tip depths. Resolution is the fraction of the tree's non-root internal
# nodes that remain resolved:
#   1   = fully bifurcating (returned unchanged)
#   0   = star tree (single root polytomy)
#   0.25 = a quarter of the resolvable nodes kept, the rest collapsed at random.
# A collapsed node becomes a hard polytomy of lineages that are still extant at the present: the
# collapsed edge's duration is absorbed into its descendants (node depths from the ORIGINAL tree are
# reimposed), so the tree stays ultrametric and no branch TIME is lost, only branching ORDER. This
# isolates the effect of not knowing the branching sequence from any change in total tree depth.

# descendant tip indices for every internal node (memoised postorder; no prop.part ordering assumed)
.descendant_tips <- function(phy){
  ntip <- length(phy$tip.label)
  ch   <- split(phy$edge[, 2], phy$edge[, 1])
  memo <- new.env(parent = emptyenv())
  get_desc <- function(node){
    if(node <= ntip) return(node)
    key <- as.character(node)
    hit <- memo[[key]]; if(!is.null(hit)) return(hit)
    res <- unlist(lapply(ch[[key]], get_desc), use.names = FALSE)
    memo[[key]] <- res; res
  }
  internal <- (ntip + 1L):(ntip + phy$Nnode)
  setNames(lapply(internal, get_desc), as.character(internal))
}

collapse_to_resolution <- function(phy, resolution){
  stopifnot(inherits(phy, "phylo"))
  if(resolution >= 1) return(phy)
  ntip <- length(phy$tip.label); root <- ntip + 1L
  collapsible <- setdiff((ntip + 1L):(ntip + phy$Nnode), root)
  n_int <- length(collapsible)
  if(n_int == 0) return(phy)
  n_keep <- round(resolution * n_int)
  if(n_keep >= n_int) return(phy)
  collapse_set <- if(n_keep <= 0) collapsible else sample(collapsible, n_int - n_keep)

  dep  <- ape::node.depth.edgelength(phy)            # time from root for every node & tip
  H    <- max(dep)
  labs <- phy$tip.label
  # original clade (tip-label set, order-independent) -> depth
  d0    <- .descendant_tips(phy)
  keyf  <- function(tip_ix) paste0(sort(labs[tip_ix]), collapse = "\r")
  depth_by_clade <- setNames(dep[as.integer(names(d0))], vapply(d0, keyf, character(1)))

  # collapse chosen edges to zero length, then di2multi to a polytomous topology
  phy0 <- phy
  phy0$edge.length[phy$edge[, 2] %in% collapse_set] <- 0
  tol  <- min(phy$edge.length[phy$edge.length > 0]) / 1e3
  phy1 <- ape::di2multi(phy0, tol = tol)

  # reimpose depths: tips at H, each surviving internal node at its ORIGINAL depth
  ntip1 <- length(phy1$tip.label); root1 <- ntip1 + 1L
  d1    <- .descendant_tips(phy1)
  ndep  <- numeric(ntip1 + phy1$Nnode)
  ndep[seq_len(ntip1)] <- H
  for(nm in names(d1)){
    k <- paste0(sort(phy1$tip.label[d1[[nm]]]), collapse = "\r")
    ndep[as.integer(nm)] <- depth_by_clade[[k]]      # every surviving clade exists in the original
  }
  ndep[root1] <- 0
  phy1$edge.length <- ndep[phy1$edge[, 2]] - ndep[phy1$edge[, 1]]
  phy1
}

# realized resolution = (resolvable internal nodes present) / (n_tips - 2), for diagnostics
tree_resolution <- function(phy){
  ntip <- length(phy$tip.label)
  (phy$Nnode - 1L) / (ntip - 2L)
}

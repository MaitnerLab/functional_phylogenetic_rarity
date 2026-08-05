# Complementarity-based greedy selection of grid cells that maximise Faith's PD (script 12).
#
# DRAFT - not yet tested on real data. Produces the CELL ORDER for the max_pd_*_area curves:
# at each step it adds the cell that adds the most NEW phylogenetic branch length (Faith's PD)
# beyond the cells already selected (complementarity). Run once per tree (time and trait) to
# get the two max-PD cell orders; FD is then measured along each order by area_fd_curve() so
# all curves share the same response.
#
# PA lock-in: if locked_cells is given, those cells are placed first (their branches marked
# covered before the greedy starts), so the greedy chooses complementary cells afterwards.
# The PD captured by the locked set alone is returned as a baseline of currently-protected PD.
#
# Marginal PD is submodular, so this could be sped up with a lazy (Minoux) max-heap that only
# re-scores a cell when it reaches the top; the current draft recomputes each step for
# clarity. TODO: add lazy greedy if too slow at ~thousands of cells.
#
#' @param tree A phylo whose tips include all of cbs$species.
#' @param cbs Output of build_cbs() (sparse cells x species matrix + species/cells). Per-cell
#'   species are derived from the sparse matrix via cbs_cell_species().
#' @param locked_cells Integer indices (into cbs$cells) to lock in first, e.g. protected-area
#'   cells. NULL for from-scratch selection.
#' @param max_area_frac Stop once this fraction of cells (= land area) has been selected.
#' @param target_pd_frac If not NULL, also stop once this fraction of total PD is covered.
#' @param fill_remaining If TRUE, once no cell adds new PD, append the rest of the cells (in
#'   given order) up to max_area_frac so the returned order spans the requested area (the PD
#'   curve is flat over this tail). Needed so all four curves span the same x-range for AUC.
#' @param verbose Print progress.
#' @return list(order, pd_curve, n_locked, baseline_pd, baseline_pd_frac, total_pd), where
#'   order is cell indices in selection order (locked cells first) and pd_curve is a data
#'   frame of cumulative area fraction and PD.

library(ape)

greedy_area_pd <- function(tree,
                           cbs,
                           locked_cells = NULL,
                           max_area_frac = 1,
                           target_pd_frac = NULL,
                           fill_remaining = TRUE,
                           verbose = FALSE){

  # --- align tree to the cbs species ---------------------------------------

  if(!all(cbs$species %in% tree$tip.label)){
    stop("Some cbs$species are missing from the tree tips.")
  }
  tree <- ape::drop.tip(tree, setdiff(tree$tip.label, cbs$species))
  tip_of_species <- match(cbs$species, tree$tip.label) # tree tip index for each cbs species

  # --- edge bookkeeping: for each node, its parent and the edge above it ----

  n_node   <- max(tree$edge)
  edge_len <- tree$edge.length
  n_edge   <- nrow(tree$edge)

  parent  <- integer(n_node)             # parent[child_node] = parent node (0 at root)
  edge_id <- integer(n_node)             # edge_id[child_node] = edge (row) above that node
  parent[tree$edge[, 2]]  <- tree$edge[, 1]
  edge_id[tree$edge[, 2]] <- seq_len(n_edge)

  # per-tip path of edge indices from the tip up to the root
  tip_edges <- vector("list", length(tree$tip.label))
  for(t in seq_along(tree$tip.label)){
    e <- integer(0); node <- t
    while(parent[node] != 0){
      e <- c(e, edge_id[node]); node <- parent[node]
    }
    tip_edges[[t]] <- e
  }

  # per-cell species indices (derived from the sparse CBS matrix)
  cell_species <- cbs_cell_species(cbs)

  # per-cell union of edge indices (spanned by the cell's species)
  cell_edges <- lapply(cell_species, function(sp_idx){
    sort(unique(unlist(tip_edges[tip_of_species[sp_idx]], use.names = FALSE)))
  })

  total_pd <- sum(edge_len)

  # --- greedy accumulation --------------------------------------------------

  covered   <- logical(n_edge)
  order      <- integer(0)
  pd_cum     <- numeric(0)
  max_cells  <- floor(max_area_frac * cbs$n_cells)

  marginal_pd <- function(c) { e <- cell_edges[[c]]; sum(edge_len[e[!covered[e]]]) }

  # lock in protected-area cells first (count toward area, define the baseline)
  n_locked <- 0L
  if(!is.null(locked_cells) && length(locked_cells) > 0){
    for(c in locked_cells){ covered[cell_edges[[c]]] <- TRUE }
    order  <- as.integer(locked_cells)
    pd_cum <- rep(sum(edge_len[covered]), length(order)) # PD after all locked cells (curve start)
    n_locked <- length(locked_cells)
  }
  baseline_pd <- if(n_locked > 0) sum(edge_len[covered]) else 0

  remaining <- setdiff(seq_len(cbs$n_cells), order)

  repeat {
    if(length(order) >= max_cells || length(remaining) == 0) break
    if(!is.null(target_pd_frac) && sum(edge_len[covered]) / total_pd >= target_pd_frac) break

    gains <- vapply(remaining, marginal_pd, numeric(1))
    best  <- which.max(gains)

    if(gains[best] <= 0){
      # PD saturated: no cell adds new branch length
      if(fill_remaining){
        take <- remaining[seq_len(min(length(remaining), max_cells - length(order)))]
        order  <- c(order, take)
        pd_cum <- c(pd_cum, rep(sum(edge_len[covered]), length(take)))
      }
      break
    }

    c_star <- remaining[best]
    covered[cell_edges[[c_star]]] <- TRUE
    order  <- c(order, c_star)
    pd_cum <- c(pd_cum, sum(edge_len[covered]))
    remaining <- remaining[-best]

    if(verbose && length(order) %% 25 == 0){
      message("selected ", length(order), " cells; PD ",
              round(100 * sum(edge_len[covered]) / total_pd, 1), "%")
    }
  }

  pd_curve <- data.frame(step      = seq_along(order),
                         n_cells   = seq_along(order),
                         area_frac = seq_along(order) / cbs$n_cells,
                         pd        = pd_cum,
                         pd_frac   = pd_cum / total_pd)

  list(order            = order,
       pd_curve         = pd_curve,
       n_locked         = n_locked,
       baseline_pd      = baseline_pd,
       baseline_pd_frac = baseline_pd / total_pd,
       total_pd         = total_pd)
}

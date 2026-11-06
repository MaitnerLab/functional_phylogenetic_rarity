# Helpers for the leave-k-out (trait-coverage) experiment on REAL data.
#
# Question: with only k of p measured traits in hand, what best recovers a species' TRUE functional
# distinctiveness, defined on all p traits? Three arms, matching the simulation in 18_sim_*:
#   traits  - functional uniqueness computed from the k visible traits only
#   time    - evolutionary distinctiveness on the time-scaled tree (ignores traits entirely)
#   trait   - evolutionary distinctiveness on a tree rescaled using ONLY the k visible traits
# Every arm is scored against the same target, functional uniqueness on all p traits.
#
# Two design choices keep the comparison clean:
#  (1) COMPLETE CASES ONLY. Using phylopars-imputed traits as the target would leak the tree into
#      the target (imputation uses the phylogeny), which would flatter the trait-scaled arm. With
#      complete data no imputation happens anywhere.
#  (2) ONE RECONSTRUCTION PER TREE. Under multivariate BM with complete data the ancestral MEANS
#      decouple across traits (E[nodes|tips] = I (x) C_nt' C_tt^-1, independent of the rate matrix),
#      so summing squared changes over a subset S of columns from a single joint fit is EXACTLY the
#      same as refitting phylopars on S alone. Verified numerically to ~1e-12 against per-subset
#      refits and against traittree::scale_branches_multidimensional. This is what makes an
#      exhaustive sweep over all 2^p - 1 subsets feasible.

suppressMessages({library(ape); library(Rphylopars); library(FNN)})

# Fair-proportion evolutionary distinctiveness (Isaac et al. 2007), O(edges), no clade matrix.
# Equivalent to caper::ed.calc(tree)$spp$ED but does not build an n x n-node membership matrix,
# which matters because we evaluate hundreds of trees that differ only in branch lengths.
ed_fair_proportion <- function(tree, ndesc = NULL) {
  n <- length(tree$tip.label)
  if (is.null(ndesc)) ndesc <- n_descendants(tree)
  w <- tree$edge.length / ndesc                       # each edge's share, per descendant tip
  ord <- reorder(tree, "cladewise", index.only = TRUE)  # parents before children
  acc <- numeric(n + tree$Nnode)
  ed <- tree$edge
  for (i in ord) acc[ed[i, 2]] <- acc[ed[i, 1]] + w[i]
  stats::setNames(acc[seq_len(n)], tree$tip.label)
}

# Number of descendant tips of the CHILD node of each edge. Depends only on topology, so it is
# computed once per tree and reused for every trait subset.
n_descendants <- function(tree) {
  n <- length(tree$tip.label)
  cnt <- integer(n + tree$Nnode)
  cnt[seq_len(n)] <- 1L
  ord <- reorder(tree, "postorder", index.only = TRUE)  # children before parents
  ed <- tree$edge
  for (i in ord) cnt[ed[i, 1]] <- cnt[ed[i, 1]] + cnt[ed[i, 2]]
  cnt[ed[, 2]]
}

# Functional uniqueness = Euclidean distance to the nearest other species in trait space. This is
# funrar::uniqueness up to division by the maximum pairwise distance, a positive constant, so all
# correlations reported here are identical to funrar's. Computed by k-d tree, which avoids the
# n x n distance matrix (about 1 GB for birds).
nn_uniqueness <- function(mat) {
  if (ncol(mat) == 1L) {                              # get.knn is exact but slower in 1-D
    o <- order(mat[, 1]); x <- mat[o, 1]
    d <- c(Inf, diff(x)); d2 <- c(diff(x), Inf)
    out <- numeric(length(x)); out[o] <- pmin(d, d2)
    return(out)
  }
  FNN::get.knn(mat, k = 1)$nn.dist[, 1]
}

# Length-weighted CV of among-branch rates implied by trait subset S, matching the estimator in
# R/compute_real_rate_cv.R so values are comparable to the bands drawn on Figure 2.
rate_cv_weighted <- function(sq_change, time_bl) {
  ok <- time_bl > 0
  x <- sq_change[ok] / time_bl[ok]; w <- time_bl[ok]
  m <- sum(w * x) / sum(w)
  sqrt(sum(w * (x - m)^2) / sum(w)) / m
}

# One joint reconstruction for one tree; returns the per-edge, per-trait squared changes from which
# any subset's trait-scaled branch lengths are obtained as sqrt(rowSums(d2[, S])).
edge_sq_changes <- function(tree, traits, trait_cols) {
  td <- traits[, c("species", trait_cols)]
  ar <- Rphylopars::phylopars(trait_data = td, tree = tree, pheno_error = FALSE)$anc_recon
  n <- length(tree$tip.label); rownames(ar)[seq_len(n)] <- seq_len(n)
  i1 <- match(tree$edge[, 1], as.integer(rownames(ar)))
  i2 <- match(tree$edge[, 2], as.integer(rownames(ar)))
  (ar[i1, trait_cols, drop = FALSE] - ar[i2, trait_cols, drop = FALSE])^2
}

# All non-empty subsets of seq_len(p), optionally capped at max_per_k randomly chosen subsets for
# each size k (full enumeration whenever choose(p, k) <= max_per_k). Sizes 1, p-1 and p are always
# enumerated in full: they are the single-trait, leave-one-out and complete-coverage cases the
# manuscript quotes.
enumerate_subsets <- function(p, max_per_k = Inf, seed = 1) {
  set.seed(seed)
  out <- list()
  for (k in seq_len(p)) {
    all_k <- utils::combn(p, k, simplify = FALSE)
    if (k %in% c(1, p - 1, p) || length(all_k) <= max_per_k) {
      sel <- all_k
    } else {
      sel <- all_k[sample.int(length(all_k), max_per_k)]
    }
    out <- c(out, sel)
  }
  out
}

# Full sweep for one taxon. Caches one RDS per replicate tree so the job is resumable and so more
# replicate trees can be added later without recomputing the ones already done.
run_leave_k_out <- function(taxon, tree_file, trait_file, cache_dir,
                            n_trees = 10, max_per_k = Inf, do_nnd_max_tips = 3000,
                            log_traits = TRUE) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  trees <- readRDS(tree_file)
  tr <- readRDS(trait_file)
  names(tr)[1] <- "species"
  tr$species <- gsub(" ", "_", tr$species)
  trait_cols <- setdiff(names(tr), "species")
  if (log_traits) tr[trait_cols] <- lapply(tr[trait_cols], function(x) log10(x))
  tr <- tr[stats::complete.cases(tr[, trait_cols]), ]          # design choice (1)
  p <- length(trait_cols)
  subsets <- enumerate_subsets(p, max_per_k = max_per_k)

  res <- list()
  for (rep_i in seq_len(n_trees)) {
    f <- file.path(cache_dir, sprintf("%s_v3_tree%03d.rds", taxon, rep_i))   # v3: adds the held-out-trait target
    if (file.exists(f)) { res[[rep_i]] <- readRDS(f); next }
    t0 <- Sys.time()
    phy <- trees[[rep_i]]
    keep <- intersect(phy$tip.label, tr$species)
    phy <- keep.tip(phy, keep)
    td <- tr[match(phy$tip.label, tr$species), ]
    td[trait_cols] <- lapply(td[trait_cols], function(x) as.numeric(scale(x)))
    mat_full <- as.matrix(td[, trait_cols])

    d2 <- edge_sq_changes(phy, td, trait_cols)                  # design choice (2)
    ndesc <- n_descendants(phy)
    time_bl <- phy$edge.length
    target <- nn_uniqueness(mat_full)                           # truth: uniqueness on all p traits
    ed_time <- ed_fair_proportion(phy, ndesc)
    # Square-root-of-time benchmark (Letten & Cornwell 2015). Under Brownian motion the EXPECTED
    # Euclidean phenotypic displacement over a branch grows with the square root of its duration,
    # not linearly, so a dated tree is a misspecified scale for phenotypic difference even under a
    # strict clock. This arm asks the obvious follow-up question: is correcting that functional
    # form enough on its own, without using any trait data?
    phy_sqrt <- phy; phy_sqrt$edge.length <- sqrt(time_bl)
    ed_time_sqrt <- ed_fair_proportion(phy_sqrt, ndesc)
    do_nnd <- length(phy$tip.label) <= do_nnd_max_tips
    nnd_time <- if (do_nnd) nn_patristic(phy) else NULL

    rows <- lapply(subsets, function(S) {
      cols <- trait_cols[S]
      sq <- rowSums(d2[, cols, drop = FALSE])
      phy_s <- phy; phy_s$edge.length <- sqrt(sq)
      ed_trait <- ed_fair_proportion(phy_s, ndesc)
      # Variance-additive alternative: use the SQUARED phenotypic change per branch, whose
      # expectation is linear in branch duration. This is the branch length one would choose to
      # make phylogenetic diversity additive in evolutionary variance rather than in phenotypic
      # distance; reported as a sensitivity, since the manuscript uses Euclidean distance.
      phy_v <- phy; phy_v$edge.length <- sq
      ed_trait_var <- ed_fair_proportion(phy_v, ndesc)
      u_vis <- nn_uniqueness(mat_full[, cols, drop = FALSE])
      row <- data.frame(
        taxon = taxon, tree_rep = rep_i, n_species = length(keep),
        n_traits_total = p, k = length(S), traits = paste(cols, collapse = "+"),
        rate_cv = rate_cv_weighted(sq, time_bl),
        r_trait_ed = cor(ed_trait, target), r_traits = cor(u_vis, target),
        r_time_ed  = cor(ed_time,  target),
        r_time_sqrt_ed = cor(ed_time_sqrt, target),
        r_trait_var_ed = cor(ed_trait_var, target),
        rho_trait_ed = cor(ed_trait, target, method = "spearman"),
        rho_traits   = cor(u_vis,   target, method = "spearman"),
        rho_time_ed  = cor(ed_time, target, method = "spearman"),
        rho_time_sqrt_ed = cor(ed_time_sqrt, target, method = "spearman"),
        stringsAsFactors = FALSE)
      if (do_nnd) {
        row$r_trait_nnd <- cor(nn_patristic(phy_s), target)
        row$r_time_nnd  <- cor(nnd_time, target)
      }
      # HELD-OUT target (C. Violle, Nov 2026): uniqueness computed from the traits NOT in S only, so the
      # rescaled tree is scored on trait dimensions it never saw. This separates genuine prediction of
      # independent axes from recovery of the information the tree was built with. The visible-traits
      # arm here measures how far the held-out axes are predictable from the measured ones through
      # trait correlation alone, which is the fair baseline for the tree. Undefined at k = p.
      hid <- setdiff(trait_cols, cols)
      if (length(hid) > 0) {
        u_hid <- nn_uniqueness(mat_full[, hid, drop = FALSE])
        row$r_trait_ed_heldout     <- cor(ed_trait, u_hid)
        row$r_traits_heldout       <- cor(u_vis, u_hid)
        row$r_time_ed_heldout      <- cor(ed_time, u_hid)
        row$r_time_sqrt_ed_heldout <- cor(ed_time_sqrt, u_hid)
        row$rho_trait_ed_heldout   <- cor(ed_trait, u_hid, method = "spearman")
        row$rho_traits_heldout     <- cor(u_vis, u_hid, method = "spearman")
        row$rho_time_ed_heldout    <- cor(ed_time, u_hid, method = "spearman")
      } else {
        row$r_trait_ed_heldout <- row$r_traits_heldout <- row$r_time_ed_heldout <- row$r_time_sqrt_ed_heldout <- NA_real_
        row$rho_trait_ed_heldout <- row$rho_traits_heldout <- row$rho_time_ed_heldout <- NA_real_
      }
      row
    })
    out <- do.call(rbind, rows)
    saveRDS(out, f)
    res[[rep_i]] <- out
    cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", rep_i, "of", n_trees,
        "| species", length(keep), "| subsets", length(subsets),
        "| mins", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
    flush.console()
  }
  do.call(rbind, res)
}

# Nearest-neighbour patristic distance per tip. Only used on small trees (see do_nnd_max_tips):
# it is the tree analogue of functional uniqueness, whereas ED is the analogue used in the
# manuscript's Figure 5, so both are reported where affordable.
nn_patristic <- function(tree) {
  d <- cophenetic.phylo(tree)
  diag(d) <- Inf
  apply(d, 1, min)[tree$tip.label]
}

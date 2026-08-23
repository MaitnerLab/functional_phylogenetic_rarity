#' @note
#' The decisive head-to-head between the two routes for combining trait and phylogenetic
#' information, on the kind of metric this manuscript actually uses.
#'
#' 22_distance_blend_comparison.R showed that blending the pairwise distance matrices
#' (Cadotte, Albert & Walker 2013, route 1) beats branch rescaling (route 2) for nearest-neighbour
#' species distinctiveness. That comparison is not the whole story, because a blended distance matrix
#' is not a tree: Faith's PD, fair-proportion evolutionary distinctiveness and PD-maximizing
#' complementarity all require one. The obvious repair, which a reviewer will demand, is to build a
#' tree FROM the blended distances by UPGMA and compare like with like.
#'
#' Arms, all scored against the same target (functional uniqueness on the FULL trait set), all as
#' fair-proportion evolutionary distinctiveness so that every arm is a tree-based quantity:
#'   time        ED on the dated tree
#'   trait-tree  ED on the tree rescaled from the visible traits (ours)
#'   blend-tree  ED on a UPGMA tree built from a * D_phylo + (1 - a) * D_trait, swept over a
#'   (traits)    nearest-neighbour uniqueness in the visible trait space, for reference only
#'
#' Usage: Rscript 23_blend_tree_comparison.R [taxon] [n_trees] [max_species]

suppressMessages({library(ape); library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")

args <- commandArgs(trailingOnly = TRUE)
taxon <- if (length(args) >= 1) args[1] else "mammals"
n_trees <- if (length(args) >= 2) as.integer(args[2]) else 3L
max_species <- if (length(args) >= 3) as.integer(args[3]) else 4000L
a_grid <- c(0, 0.125, 0.25, 0.5, 1)

cfg <- list(mammals = list(tree = "phylogenies/mammal_trees.rds",
                           traits = "trait_data/unique_traits/mammals.rds"),
            birds   = list(tree = "phylogenies/bird_trees.rds",
                           traits = "trait_data/unique_traits/birds.rds"))[[taxon]]
cache_dir <- "surrogacy_leave_k_out"; dir.create(cache_dir, showWarnings = FALSE)

trees <- readRDS(cfg$tree)
tr <- readRDS(cfg$traits); names(tr)[1] <- "species"
tr$species <- gsub(" ", "_", tr$species)
trait_cols <- setdiff(names(tr), "species")
tr[trait_cols] <- lapply(tr[trait_cols], function(x) log10(x))
tr <- tr[stats::complete.cases(tr[, trait_cols]), ]
p <- length(trait_cols)
subsets <- enumerate_subsets(p)
norm_max <- function(m) m / max(m)

# UPGMA tree from a distance matrix, then fair-proportion ED on it. The UPGMA tree has its own
# topology, so descendant counts must be recomputed rather than reused from the phylogeny.
ed_from_dist <- function(D) {
  h <- stats::hclust(stats::as.dist(D), method = "average")
  ph <- ape::as.phylo(h)
  ed_fair_proportion(ph)
}

res <- list()
for (rep_i in seq_len(n_trees)) {
  f <- file.path(cache_dir, sprintf("%s_blendtree%03d.rds", taxon, rep_i))
  if (file.exists(f)) { res[[rep_i]] <- readRDS(f); next }
  t0 <- Sys.time()
  phy <- trees[[rep_i]]
  keep <- intersect(phy$tip.label, tr$species)
  if (length(keep) > max_species) keep <- sample(keep, max_species)
  phy <- keep.tip(phy, keep)
  td <- tr[match(phy$tip.label, tr$species), ]
  td[trait_cols] <- lapply(td[trait_cols], function(x) as.numeric(scale(x)))
  mat_full <- as.matrix(td[, trait_cols])

  d2 <- edge_sq_changes(phy, td, trait_cols)
  ndesc <- n_descendants(phy)
  target <- nn_uniqueness(mat_full)
  D_phylo <- norm_max(cophenetic.phylo(phy))
  ed_time <- ed_fair_proportion(phy, ndesc)

  rows <- lapply(subsets, function(S) {
    cols <- trait_cols[S]
    phy_s <- phy; phy_s$edge.length <- sqrt(rowSums(d2[, cols, drop = FALSE]))
    ed_trait <- ed_fair_proportion(phy_s, ndesc)
    X <- mat_full[, cols, drop = FALSE]
    D_tr <- norm_max(as.matrix(stats::dist(X)))
    bl <- vapply(a_grid, function(a) {
      e <- ed_from_dist(a * D_phylo + (1 - a) * D_tr)
      cor(e[td$species], target)
    }, numeric(1))
    names(bl) <- sprintf("r_blendtree_a%03d", round(a_grid * 100))
    data.frame(taxon = taxon, tree_rep = rep_i, n_species = length(keep),
               k = length(S), traits = paste(cols, collapse = "+"),
               r_traits = cor(nn_uniqueness(X), target),
               r_time_ed = cor(ed_time, target),
               r_trait_ed = cor(ed_trait, target),
               r_blendtree_best = max(bl),
               a_best = a_grid[which.max(bl)],
               as.list(bl), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  saveRDS(out, f); res[[rep_i]] <- out
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", rep_i, "of", n_trees, "| species", length(keep),
      "| mins", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); flush.console()
}

raw <- do.call(rbind, res)
write_csv(raw, sprintf("tables/blend_tree_%s_raw.csv", taxon))
summ <- raw %>% group_by(taxon, k) %>%
  summarise(n = n(), mean_traits = mean(r_traits), mean_time_ed = mean(r_time_ed),
            mean_trait_ed = mean(r_trait_ed), mean_blendtree_best = mean(r_blendtree_best),
            median_a_best = median(a_best),
            pct_ours_over_blendtree = mean(r_trait_ed > r_blendtree_best), .groups = "drop")
write_csv(summ, sprintf("tables/blend_tree_%s_summary.csv", taxon))
cat("\n== ED on our rescaled tree vs ED on a UPGMA tree built from blended distances ==\n\n")
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("\nDONE 23_blend_tree_comparison\n")

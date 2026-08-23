#' @note
#' Rescaling branches versus blending distances: a head-to-head against the other way of combining
#' trait and phylogenetic information.
#'
#' Cadotte, Albert & Walker (2013, Ecol. Lett. 16:1234-1244) describe two routes to combining
#' functional and phylogenetic information about how different species are. Route 1 blends the two
#' PAIRWISE DISTANCE matrices, D_comb = a * D_phylo + (1 - a) * D_trait, with a mixing parameter.
#' Route 2, which this manuscript takes, transforms the BRANCH LENGTHS so that one tree carries both.
#' The obvious reviewer question is whether route 2 buys anything over route 1, and this script
#' answers it on real data.
#'
#' Design mirrors 21_leave_k_out_surrogacy.R: for every non-empty subset of the measured traits, each
#' method sees only those traits, and every method is scored against the same target, functional
#' uniqueness computed on the FULL trait set. Complete-case species only, so no imputation can leak
#' the phylogeny into the target.
#'
#' All arms are nearest-neighbour distinctiveness, so the comparison is like for like:
#'   traits      nearest neighbour in the visible trait space
#'   time        nearest patristic neighbour on the dated tree
#'   trait-tree  nearest patristic neighbour on the tree rescaled from the visible traits (ours)
#'   blend(a)    nearest neighbour under a * D_phylo + (1 - a) * D_trait, both matrices scaled to
#'               unit maximum first, swept over a and reported at the competitor's BEST a, which
#'               deliberately flatters route 1: it is given an oracle choice of mixing parameter that
#'               a practitioner could not make without already knowing the answer.
#'
#' Usage: Rscript 22_distance_blend_comparison.R [taxon] [n_trees] [max_species]

suppressMessages({library(ape); library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")

args <- commandArgs(trailingOnly = TRUE)
taxon <- if (length(args) >= 1) args[1] else "mammals"
n_trees <- if (length(args) >= 2) as.integer(args[2]) else 3L
max_species <- if (length(args) >= 3) as.integer(args[3]) else 4000L
a_grid <- seq(0, 1, by = 0.125)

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

res <- list()
for (rep_i in seq_len(n_trees)) {
  f <- file.path(cache_dir, sprintf("%s_blend_tree%03d.rds", taxon, rep_i))
  if (file.exists(f)) { res[[rep_i]] <- readRDS(f); next }
  t0 <- Sys.time()
  phy <- trees[[rep_i]]
  keep <- intersect(phy$tip.label, tr$species)
  if (length(keep) > max_species) keep <- sample(keep, max_species)   # keeps the n x n matrices tractable
  phy <- keep.tip(phy, keep)
  td <- tr[match(phy$tip.label, tr$species), ]
  td[trait_cols] <- lapply(td[trait_cols], function(x) as.numeric(scale(x)))
  mat_full <- as.matrix(td[, trait_cols])

  d2 <- edge_sq_changes(phy, td, trait_cols)
  target <- nn_uniqueness(mat_full)
  # NOTE: diagonals stay 0 until AFTER blending. Masking with Inf first makes the endpoints
  # 0 * Inf = NaN, which silently propagates to the nearest-neighbour minima.
  D_phylo <- norm_max(cophenetic.phylo(phy))
  nn_of <- function(D) { diag(D) <- Inf; apply(D, 1, min) }
  nnd_time <- nn_of(D_phylo)

  rows <- lapply(subsets, function(S) {
    cols <- trait_cols[S]
    phy_s <- phy; phy_s$edge.length <- sqrt(rowSums(d2[, cols, drop = FALSE]))
    D_tt <- norm_max(cophenetic.phylo(phy_s))
    nnd_trait <- nn_of(D_tt)

    X <- mat_full[, cols, drop = FALSE]
    D_tr <- norm_max(as.matrix(stats::dist(X)))

    blend <- vapply(a_grid, function(a) cor(nn_of(a * D_phylo + (1 - a) * D_tr), target), numeric(1))
    names(blend) <- sprintf("r_blend_a%03d", round(a_grid * 100))

    data.frame(taxon = taxon, tree_rep = rep_i, n_species = length(keep),
               k = length(S), traits = paste(cols, collapse = "+"),
               r_traits = cor(nn_uniqueness(X), target),
               r_time = cor(nnd_time, target),
               r_trait_tree = cor(nnd_trait, target),
               r_blend_best = max(blend),
               a_best = a_grid[which.max(blend)],
               as.list(blend),
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  saveRDS(out, f); res[[rep_i]] <- out
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", rep_i, "of", n_trees, "| species", length(keep),
      "| mins", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); flush.console()
}

raw <- do.call(rbind, res)
write_csv(raw, sprintf("tables/distance_blend_%s_raw.csv", taxon))

summ <- raw %>% group_by(taxon, k) %>%
  summarise(n = n(),
            mean_traits = mean(r_traits), mean_time = mean(r_time),
            mean_trait_tree = mean(r_trait_tree), mean_blend_best = mean(r_blend_best),
            median_a_best = median(a_best),
            pct_tree_over_blend = mean(r_trait_tree > r_blend_best), .groups = "drop")
write_csv(summ, sprintf("tables/distance_blend_%s_summary.csv", taxon))

cat("\n== rescaling branches vs blending distances, scored against TRUE functional distinctiveness ==\n")
cat("(blend is reported at its best mixing parameter per subset, an oracle advantage)\n\n")
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("\nDONE 22_distance_blend_comparison\n")

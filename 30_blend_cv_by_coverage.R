#' @note
#' Table S12 with an honestly chosen mixing weight.
#'
#' The published version of Table S12 reports the blend at a FIXED weight of 0.125. That flatters it:
#' on mammals 0.125 is the best available weight in 70 percent of trait subsets, so the blend is
#' handed a tuned weight for free while the two trees have no free parameter. On birds it is not even
#' a good fixed choice, the best weight being 0 from three traits up, costing 0.059 on average.
#'
#' This script reproduces the design of 22_distance_blend_comparison.R exactly and adds the weight a
#' practitioner could actually choose: cross-validated within the measured traits, holding out each
#' trait in turn and taking the weight whose blended distances best reproduce the held-out trait's own
#' distances over all pairs (the distance-structure criterion of 27, used throughout the manuscript).
#' All columns are computed on the same species set in one pass, so the fixed, cross-validated and
#' best-available weights are directly comparable.
#'
#' k = 1 admits no cross-validation: leaving one trait out of one leaves nothing to rebuild the trait
#' distances from. Those rows are reported as NA rather than filled in, since a practitioner with a
#' single trait genuinely has nothing to tune on.
#'
#' SPEED. The cross-validation criterion is cor(a*P + (1-a)*R, H) over the lower triangle. Building
#' that blended matrix for every weight and fold is what makes the naive version intractable at 3,000
#' species (72 MB per matrix, 54 per subset). Because correlation is a ratio of (co)variances, all
#' weights follow in closed form from cov(P,H), cov(R,H), cov(P,R), var(P), var(R) and sd(H), which
#' are computed once per fold. The result is identical, to floating point.
#'
#' Usage: Rscript 30_blend_cv_by_coverage.R [taxon] [n_trees] [max_species]

suppressMessages({library(ape); library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")

args <- commandArgs(trailingOnly = TRUE)
taxon <- if (length(args) >= 1) args[1] else "mammals"
n_trees <- if (length(args) >= 2) as.integer(args[2]) else 3L
max_species <- if (length(args) >= 3) as.integer(args[3]) else 4000L
a_grid <- seq(0, 1, by = 0.125)
max_folds <- 6L

cfg <- list(mammals = list(tree = "phylogenies/mammal_trees.rds",
                           traits = "trait_data/unique_traits/mammals.rds"),
            birds   = list(tree = "phylogenies/bird_trees.rds",
                           traits = "trait_data/unique_traits/birds.rds"))[[taxon]]
cache_dir <- "surrogacy_leave_k_out"; dir.create(cache_dir, showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

trees <- readRDS(cfg$tree)
tr <- readRDS(cfg$traits); names(tr)[1] <- "species"
tr$species <- gsub(" ", "_", tr$species)
trait_cols <- setdiff(names(tr), "species")
tr[trait_cols] <- lapply(tr[trait_cols], function(x) log10(x))
tr <- tr[stats::complete.cases(tr[, trait_cols]), ]
p <- length(trait_cols)
subsets <- enumerate_subsets(p)
norm_max <- function(m) m / max(m)
nn_of <- function(D) { diag(D) <- Inf; apply(D, 1, min) }

# cor(a*P + (1-a)*R, H) for every a, from summary statistics rather than n x n temporaries
cor_blend_vec <- function(Pv, Rv, Hv, a_grid) {
  vP <- stats::var(Pv); vR <- stats::var(Rv)
  cPR <- stats::cov(Pv, Rv); cPH <- stats::cov(Pv, Hv); cRH <- stats::cov(Rv, Hv)
  sH <- stats::sd(Hv)
  vapply(a_grid, function(a) {
    num <- a * cPH + (1 - a) * cRH
    v   <- a^2 * vP + (1 - a)^2 * vR + 2 * a * (1 - a) * cPR
    if (v <= 0 || sH <= 0) NA_real_ else num / (sqrt(v) * sH)
  }, numeric(1))
}

res <- list()
for (rep_i in seq_len(n_trees)) {
  f <- file.path(cache_dir, sprintf("%s_blendcvcov%03d.rds", taxon, rep_i))
  if (file.exists(f)) { res[[rep_i]] <- readRDS(f); next }
  t0 <- Sys.time()
  set.seed(4000L + rep_i)                      # 22 subsampled without a seed; fix it here
  phy <- trees[[rep_i]]
  keep <- intersect(phy$tip.label, tr$species)
  if (length(keep) > max_species) keep <- sample(keep, max_species)
  phy <- keep.tip(phy, keep)
  td <- tr[match(phy$tip.label, tr$species), ]
  td[trait_cols] <- lapply(td[trait_cols], function(x) as.numeric(scale(x)))
  mat_full <- as.matrix(td[, trait_cols])

  d2 <- edge_sq_changes(phy, td, trait_cols)
  target <- nn_uniqueness(mat_full)
  D_phylo <- norm_max(cophenetic.phylo(phy))
  nnd_time <- nn_of(D_phylo)
  lt <- lower.tri(D_phylo)
  Pv <- D_phylo[lt]

  rows <- lapply(subsets, function(S) {
    cols <- trait_cols[S]; k <- length(cols)
    phy_s <- phy; phy_s$edge.length <- sqrt(rowSums(d2[, cols, drop = FALSE]))
    nnd_trait <- nn_of(norm_max(cophenetic.phylo(phy_s)))
    X <- mat_full[, cols, drop = FALSE]
    D_tr <- norm_max(as.matrix(stats::dist(X)))

    # performance of every weight against the TRUE target (nearest-neighbour distinctiveness)
    blend <- vapply(a_grid, function(a) cor(nn_of(a * D_phylo + (1 - a) * D_tr), target), numeric(1))

    a_cv <- NA_real_
    if (k >= 2) {
      folds <- if (k <= max_folds) seq_len(k) else sample.int(k, max_folds)
      cvmat <- vapply(folds, function(j) {
        Rv <- norm_max(as.matrix(stats::dist(X[, -j, drop = FALSE])))[lt]
        Hv <- norm_max(as.matrix(stats::dist(X[,  j, drop = FALSE])))[lt]
        cor_blend_vec(Pv, Rv, Hv, a_grid)
      }, numeric(length(a_grid)))
      a_cv <- a_grid[which.max(rowMeans(cvmat, na.rm = TRUE))]
    }

    data.frame(taxon = taxon, tree_rep = rep_i, n_species = length(keep),
               k = k, traits = paste(cols, collapse = "+"),
               r_traits = cor(nn_uniqueness(X), target),
               r_time = cor(nnd_time, target),
               r_trait_tree = cor(nnd_trait, target),
               r_blend_a012 = blend[match(0.125, a_grid)],
               r_blend_best = max(blend), a_best = a_grid[which.max(blend)],
               a_cv = a_cv,
               r_blend_cv = if (is.na(a_cv)) NA_real_ else blend[match(a_cv, a_grid)],
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  saveRDS(out, f); res[[rep_i]] <- out
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", rep_i, "of", n_trees,
      "| species", length(keep),
      "| mins", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); flush.console()
}

raw <- do.call(rbind, res)
write_csv(raw, sprintf("tables/blend_cv_coverage_%s_raw.csv", taxon))

# NOTE: summary columns must not reuse raw column names; a shadowed column silently turns later
# comparisons into scalar comparisons. See dplyr-summarise-shadowing.
summ <- raw %>% group_by(taxon, k) %>%
  summarise(subsets = n(),
            mean_traits = mean(r_traits), mean_time = mean(r_time),
            mean_trait_tree = mean(r_trait_tree),
            mean_blend_a012 = mean(r_blend_a012),
            mean_blend_cv = mean(r_blend_cv), mean_blend_best = mean(r_blend_best),
            med_a_cv = median(a_cv), med_a_best = median(a_best),
            .groups = "drop")
write_csv(summ, sprintf("tables/blend_cv_coverage_%s_summary.csv", taxon))

cat("\n== Table S12 with a cross-validated weight ==\n\n")
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("\nDONE 30_blend_cv_by_coverage\n")

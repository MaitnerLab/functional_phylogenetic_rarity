#' @note
#' Can a practitioner actually choose the blend's mixing parameter?
#'
#' Blending trait and phylogenetic distances (Cadotte, Albert & Walker 2013) needs a weight a in
#' D = a * D_phylo + (1 - a) * D_trait. Scripts 22 to 24 gave the blend that weight for free, either
#' per subset or as a single global value, in both cases chosen by comparing against the true answer.
#' No practitioner can do that. This script tests the honest alternative: estimate a by
#' cross-validation within the measured traits, then judge the result against the truth.
#'
#' Procedure, for a set S of k measured traits:
#'   for each held-out trait j in S:
#'     build D_trait from S \ {j}, blend with D_phylo over a grid of a,
#'     score each a by how well the blend's nearest-neighbour distinctiveness predicts the
#'     uniqueness of trait j ALONE (the axis that was withheld)
#'   average the score curve over folds, take a_cv = argmax
#'   apply a_cv to the blend built from ALL of S, and only then score against the TRUE target,
#'   functional uniqueness over the complete trait set
#'
#' The truth is therefore used to report, never to tune. Two comparisons matter:
#'   a_cv vs a_oracle   how far honest tuning lands from the best possible weight
#'   blend(a_cv) vs ours  whether the blend still beats branch rescaling once tuning is honest
#'
#' NOTE k = 1 admits no cross-validation: leaving one trait out of one leaves D_trait empty and a has
#' no effect on the ordering. Those subsets are reported separately with a_cv = NA, since a
#' practitioner with a single trait has nothing to tune on. That is not a technicality: k = 1 and
#' k = 2 are where the blend looked strongest on real data.
#'
#' Usage: Rscript 25_blend_cv_tuning.R [taxon] [n_trees] [max_species]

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
subsets <- Filter(function(S) length(S) >= 1, enumerate_subsets(p))
norm_max <- function(m) m / max(m)
nn_of <- function(D) { diag(D) <- Inf; apply(D, 1, min) }

# Nearest-neighbour distance under a blend, WITHOUT materialising the blended matrix. Forming
# a * D1 + (1 - a) * D2 costs a full n x n temporary for every value of a and every fold, which is
# what exhausted memory on the first attempt (9 weights x up to 8 folds x 8.7 MB, plus GC lag,
# alongside a parallel sweep). Working in row blocks caps the temporary at block x n.
nn_blend <- function(D1, D2, a, block = 256L) {
  n <- nrow(D1); out <- numeric(n)
  for (i in seq(1L, n, by = block)) {
    idx <- i:min(i + block - 1L, n)
    M <- a * D1[idx, , drop = FALSE] + (1 - a) * D2[idx, , drop = FALSE]
    M[cbind(seq_along(idx), idx)] <- Inf          # mask each row's own diagonal entry
    out[idx] <- apply(M, 1L, min)
  }
  out
}

res <- list()
for (rep_i in seq_len(n_trees)) {
  f <- file.path(cache_dir, sprintf("%s_blendcv%03d.rds", taxon, rep_i))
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
  target <- nn_uniqueness(mat_full)              # the truth: uniqueness over ALL traits
  D_time <- norm_max(cophenetic.phylo(phy))

  rows <- lapply(subsets, function(S) {
    cols <- trait_cols[S]; k <- length(cols)
    phy_s <- phy; phy_s$edge.length <- sqrt(rowSums(d2[, cols, drop = FALSE]))
    r_ours <- cor(nn_of(norm_max(cophenetic.phylo(phy_s))), target)

    D_tr_full <- norm_max(as.matrix(stats::dist(mat_full[, cols, drop = FALSE])))
    perf <- vapply(a_grid, function(a) cor(nn_blend(D_time, D_tr_full, a), target), numeric(1))

    if (k >= 2) {
      # cross-validate a WITHIN the measured traits: predict each held-out measured axis
      cv <- rowMeans(vapply(seq_len(k), function(j) {
        rest <- cols[-j]
        D_rest <- norm_max(as.matrix(stats::dist(mat_full[, rest, drop = FALSE])))
        held <- nn_uniqueness(mat_full[, cols[j], drop = FALSE])
        vapply(a_grid, function(a) cor(nn_blend(D_time, D_rest, a), held), numeric(1))
      }, numeric(length(a_grid))))
      a_cv <- a_grid[which.max(cv)]
    } else {
      a_cv <- NA_real_
    }
    data.frame(taxon = taxon, tree_rep = rep_i, k = k, n_species = length(keep),
               traits = paste(cols, collapse = "+"),
               r_ours = r_ours,
               r_blend_oracle = max(perf), a_oracle = a_grid[which.max(perf)],
               r_blend_cv = if (is.na(a_cv)) NA_real_ else perf[match(a_cv, a_grid)],
               a_cv = a_cv,
               r_blend_a25 = perf[match(0.25, a_grid)],
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  saveRDS(out, f); res[[rep_i]] <- out
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", rep_i, "of", n_trees,
      "| mins", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); flush.console()
}

raw <- do.call(rbind, res)
write_csv(raw, sprintf("tables/blend_cv_%s_raw.csv", taxon))

summ <- raw %>% group_by(taxon, k) %>%
  summarise(n = n(),
            ours = mean(r_ours),
            blend_oracle = mean(r_blend_oracle),
            blend_cv = mean(r_blend_cv),
            blend_fixed_a25 = mean(r_blend_a25),
            a_oracle = median(a_oracle), a_cv = median(a_cv),
            pct_ours_over_cv = mean(r_ours > r_blend_cv),
            cv_cost = mean(r_blend_oracle - r_blend_cv), .groups = "drop")
write_csv(summ, sprintf("tables/blend_cv_%s_summary.csv", taxon))

cat("\n== can the mixing parameter be chosen without seeing the answer? ==\n")
cat("(k = 1 has no cross-validation available and is reported as NA)\n\n")
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("\nDONE 25_blend_cv_tuning\n")

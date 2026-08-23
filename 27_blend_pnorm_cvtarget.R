#' @note
#' Two corrections to how we have been testing the blending route, run together because they share
#' the same machinery.
#'
#' (1) P-NORM. Cadotte, Albert & Walker (2013) define the functional-phylogenetic distance as a
#'     p-norm, FPDist = (a*PDist^p + (1-a)*FDist^p)^(1/p), with p = 2 by convention, and both R
#'     implementations (pez::funct.phylo.dist, funphylocom::FPDist) expose p. Every blend arm we have
#'     run so far used a linear mixture, which is the p = 1 case, so we may have been comparing
#'     against a variant rather than the published method.
#'
#' (2) CROSS-VALIDATION TARGET. Our fold criterion maximised the correlation between the blend's
#'     nearest-neighbour distinctiveness and the held-out trait's own nearest-neighbour uniqueness,
#'     computed on ONE axis. In one dimension that quantity is just the gap to the nearest value in a
#'     sorted vector: skewed, tie-dominated and noisy. The natural alternative compares distance
#'     STRUCTURES, correlating the blended distances with the held-out trait's distance matrix over
#'     all pairs, which is the direct analogue of recovering an unmeasured axis.
#'
#' Both are evaluated against the same target as before: nearest-neighbour uniqueness over the FULL
#' trait set, which no arm sees. Mammals, complete cases, species subsampled for tractable pairwise
#' work. Usage: Rscript 27_blend_pnorm_cvtarget.R [n_species] [n_subsets] [n_trees]

suppressMessages({library(ape); library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")

args <- commandArgs(trailingOnly = TRUE)
n_spp     <- if (length(args) >= 1) as.integer(args[1]) else 600L
n_subsets <- if (length(args) >= 2) as.integer(args[2]) else 100L
n_trees   <- if (length(args) >= 3) as.integer(args[3]) else 3L
a_grid <- seq(0, 1, by = 0.125)
max_folds <- 4L

tr <- readRDS("trait_data/unique_traits/mammals.rds"); names(tr)[1] <- "species"
tr$species <- gsub(" ", "_", tr$species)
tcol <- setdiff(names(tr), "species")
tr[tcol] <- lapply(tr[tcol], function(x) log10(x))
tr <- tr[stats::complete.cases(tr[, tcol]), ]
trees <- readRDS("phylogenies/mammal_trees.rds")
p <- length(tcol)
set.seed(9)
subsets <- enumerate_subsets(p)
subsets <- subsets[sort(sample.int(length(subsets), min(n_subsets, length(subsets))))]

nm <- function(m) m / max(m)
nn_of <- function(D) { diag(D) <- Inf; apply(D, 1, min) }
# p-norm blend: p = 1 reproduces what we ran before, p = 2 is the published default
blend <- function(P, F, a, pn) if (pn == 1) a * P + (1 - a) * F else (a * P^pn + (1 - a) * F^pn)^(1 / pn)

out <- list()
for (rep_i in seq_len(n_trees)) {
  phy <- trees[[rep_i]]
  keep <- intersect(phy$tip.label, tr$species)
  set.seed(100 + rep_i); keep <- sample(keep, min(n_spp, length(keep)))
  phy <- keep.tip(phy, keep)
  td <- tr[match(phy$tip.label, tr$species), ]
  td[tcol] <- lapply(td[tcol], function(x) as.numeric(scale(x)))
  X <- as.matrix(td[, tcol])
  d2 <- edge_sq_changes(phy, td, tcol)
  target <- nn_uniqueness(X)
  D_time <- nm(cophenetic.phylo(phy))
  lt <- lower.tri(D_time)                      # fixed pair index for the Mantel-style criterion
  Pv <- D_time[lt]

  for (S in subsets) {
    cols <- tcol[S]; k <- length(cols)
    D_tr <- nm(as.matrix(stats::dist(X[, cols, drop = FALSE])))
    phy_s <- phy; phy_s$edge.length <- sqrt(rowSums(d2[, cols, drop = FALSE]))
    r_ours <- cor(nn_of(nm(cophenetic.phylo(phy_s))), target)

    for (pn in c(1, 2)) {
      perf <- vapply(a_grid, function(a) cor(nn_of(blend(D_time, D_tr, a, pn)), target), numeric(1))
      a_or <- a_grid[which.max(perf)]
      a_nn <- a_mn <- NA_real_
      if (k >= 2) {
        folds <- if (k <= max_folds) seq_len(k) else sample.int(k, max_folds)
        cv_nn <- cv_mn <- matrix(NA_real_, length(a_grid), length(folds))
        for (fi in seq_along(folds)) {
          j <- folds[fi]
          D_rest <- nm(as.matrix(stats::dist(X[, cols[-j], drop = FALSE])))
          held_u <- nn_uniqueness(X[, cols[j], drop = FALSE])         # criterion (1), 1-D uniqueness
          D_held <- nm(as.matrix(stats::dist(X[, cols[j], drop = FALSE])))
          Hv <- D_held[lt]                                            # criterion (2), all pairs
          for (ai in seq_along(a_grid)) {
            B <- blend(D_time, D_rest, a_grid[ai], pn)
            cv_nn[ai, fi] <- cor(nn_of(B), held_u)
            cv_mn[ai, fi] <- cor(B[lt], Hv)
          }
        }
        a_nn <- a_grid[which.max(rowMeans(cv_nn, na.rm = TRUE))]
        a_mn <- a_grid[which.max(rowMeans(cv_mn, na.rm = TRUE))]
      }
      out[[length(out) + 1]] <- data.frame(
        tree = rep_i, k = k, p_norm = pn, traits = paste(cols, collapse = "+"),
        r_ours = r_ours, r_oracle = max(perf), a_oracle = a_or,
        a_cv_nn = a_nn, r_cv_nn = if (is.na(a_nn)) NA_real_ else perf[match(a_nn, a_grid)],
        a_cv_mantel = a_mn, r_cv_mantel = if (is.na(a_mn)) NA_real_ else perf[match(a_mn, a_grid)])
    }
  }
  cat(format(Sys.time(), "%H:%M:%S"), "tree", rep_i, "of", n_trees, "done\n"); flush.console()
}
raw <- do.call(rbind, out)
write_csv(raw, "tables/blend_pnorm_cvtarget_mammals.csv")

cat("\n== p-norm: does the published p = 2 change the comparison? ==\n")
print(as.data.frame(raw %>% group_by(p_norm) %>%
  summarise(ours = mean(r_ours), blend_oracle = mean(r_oracle),
            ours_beats_oracle_blend = mean(r_ours > r_oracle), .groups = "drop")), row.names = FALSE, digits = 3)

cat("\n== cross-validation target: 1-D uniqueness vs Mantel-style, at each p ==\n")
# NOTE: summarise() evaluates sequentially, so a column named after its input SHADOWS it and every
# later expression sees the summary value, not the data. Naming these med_* keeps the hit rates
# comparing per-row values rather than two scalar medians (which yields exactly 0 or 1).
print(as.data.frame(raw %>% filter(!is.na(a_cv_nn)) %>% group_by(p_norm) %>%
  summarise(n = n(),
            med_a_oracle = median(a_oracle),
            med_a_cv_nn = median(a_cv_nn),
            hit_nn = mean(a_cv_nn == a_oracle),
            near_nn = mean(abs(a_cv_nn - a_oracle) <= 0.1251),
            cost_nn = mean(r_oracle - r_cv_nn),
            med_a_cv_mantel = median(a_cv_mantel),
            hit_mantel = mean(a_cv_mantel == a_oracle),
            near_mantel = mean(abs(a_cv_mantel - a_oracle) <= 0.1251),
            cost_mantel = mean(r_oracle - r_cv_mantel), .groups = "drop")),
  row.names = FALSE, digits = 3)
cat("\nDONE 27_blend_pnorm_cvtarget\n")

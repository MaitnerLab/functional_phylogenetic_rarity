#' @note
#' Should the p-norm be estimated too, or fixed at the convention?
#'
#' We cross-validate the blending weight a because the literature offers no default for it. The same
#' argument applies to p, which we simply set to 2. This script asks whether p is identifiable from
#' the same data: it scores a two-dimensional grid over (a, p) with the Mantel fold criterion, and
#' also scores each (a, p) against the TRUE target (uniqueness over the full trait set) so the
#' cross-validated surface can be compared with the surface it is trying to find.
#'
#' Three outcomes, each implying a different recommendation:
#'   a clear interior optimum in p  -> estimate p alongside a
#'   a flat surface in p            -> p is weakly identified; fix it at 2 and say why
#'   a ridge (a and p trade off)    -> the pair is jointly unidentified; fix p and tune a only
#'
#' Mammals, complete cases, species subsampled to keep the all-pairs criterion tractable.
#' Usage: Rscript 28_blend_pnorm_identifiability.R [n_species] [n_subsets] [n_trees]

suppressMessages({library(ape); library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")

args      <- commandArgs(trailingOnly = TRUE)
n_spp     <- if (length(args) >= 1) as.integer(args[1]) else 500L
n_subsets <- if (length(args) >= 2) as.integer(args[2]) else 60L
n_trees   <- if (length(args) >= 3) as.integer(args[3]) else 3L
tag       <- if (length(args) >= 4) args[4] else "main"

a_grid <- seq(0, 1, by = 0.125)
# The first run put the optimum at the LOWEST p tested, so the grid did not bracket it. The "low"
# tag extends below 0.5. Note p < 1 is not a norm: the triangle inequality fails, so the result is a
# dissimilarity rather than a metric, which matters for anything downstream that assumes one.
p_grid <- if (tag == "low") c(0.1, 0.25, 0.5, 0.75, 1, 2) else c(0.5, 1, 1.5, 2, 3, 5)

tr <- readRDS("trait_data/unique_traits/mammals.rds"); names(tr)[1] <- "species"
tr$species <- gsub(" ", "_", tr$species)
tcol <- setdiff(names(tr), "species")
tr[tcol] <- lapply(tr[tcol], function(x) log10(x))
tr <- tr[stats::complete.cases(tr[, tcol]), ]
trees <- readRDS("phylogenies/mammal_trees.rds")
set.seed(11)
subsets <- enumerate_subsets(length(tcol))
subsets <- Filter(function(S) length(S) >= 2, subsets)     # tuning needs at least two traits
subsets <- subsets[sort(sample.int(length(subsets), min(n_subsets, length(subsets))))]

nmx  <- function(m) m / max(m)
nnmin <- function(D) { diag(D) <- Inf; apply(D, 1, min) }
blend <- function(P, F, a, p) if (p == 1) a * P + (1 - a) * F else (a * P^p + (1 - a) * F^p)^(1 / p)

# Checkpoint per tree. A first attempt at the extended grid ran for 45 minutes and was killed
# during the last tree, losing everything, because results were only written at the end.
cache_dir <- "surrogacy_leave_k_out"
dir.create(cache_dir, showWarnings = FALSE)

out <- list()
for (rep_i in seq_len(n_trees)) {
  cache_file <- file.path(cache_dir, sprintf("pnorm_%s_tree%03d.rds", tag, rep_i))
  if (file.exists(cache_file)) {
    out <- c(out, readRDS(cache_file))
    cat("tree", rep_i, "restored from cache
"); flush.console()
    next
  }
  tree_out <- list()
  phy <- trees[[rep_i]]
  keep <- intersect(phy$tip.label, tr$species)
  set.seed(200 + rep_i); keep <- sample(keep, min(n_spp, length(keep)))
  phy <- keep.tip(phy, keep)
  td <- tr[match(phy$tip.label, tr$species), ]
  td[tcol] <- lapply(td[tcol], function(x) as.numeric(scale(x)))
  X <- as.matrix(td[, tcol])
  target <- nn_uniqueness(X)
  P <- nmx(cophenetic.phylo(phy))
  lt <- lower.tri(P)

  for (S in subsets) {
    cols <- tcol[S]; k <- length(cols)
    F_all <- nmx(as.matrix(stats::dist(X[, cols, drop = FALSE])))

    # truth surface: how well does each (a, p) recover the full trait space?
    truth <- outer(seq_along(a_grid), seq_along(p_grid), Vectorize(function(ai, pi)
      cor(nnmin(blend(P, F_all, a_grid[ai], p_grid[pi])), target)))

    # cross-validated surface, from held-out measured traits only
    cvs <- array(NA_real_, c(length(a_grid), length(p_grid), k))
    for (j in seq_len(k)) {
      F_rest <- nmx(as.matrix(stats::dist(X[, cols[-j], drop = FALSE])))
      H <- nmx(as.matrix(stats::dist(X[, cols[j], drop = FALSE])))[lt]
      for (pi in seq_along(p_grid)) for (ai in seq_along(a_grid))
        cvs[ai, pi, j] <- cor(blend(P, F_rest, a_grid[ai], p_grid[pi])[lt], H)
    }
    cv <- apply(cvs, c(1, 2), mean, na.rm = TRUE)

    best_t <- which(truth == max(truth), arr.ind = TRUE)[1, ]
    best_c <- which(cv == max(cv), arr.ind = TRUE)[1, ]
    tree_out[[length(tree_out) + 1]] <- data.frame(
      tree = rep_i, k = k, traits = paste(cols, collapse = "+"),
      a_truth = a_grid[best_t[1]], p_truth = p_grid[best_t[2]], r_truth = max(truth),
      a_cv = a_grid[best_c[1]], p_cv = p_grid[best_c[2]],
      r_at_cv = truth[best_c[1], best_c[2]],
      # what does fixing p = 2 and tuning only a cost, on the same folds?
      a_cv_p2 = a_grid[which.max(cv[, match(2, p_grid)])],
      r_at_cv_p2 = truth[which.max(cv[, match(2, p_grid)]), match(2, p_grid)],
      # how flat is the truth surface across p, at the best a for each p?
      spread_over_p = diff(range(apply(truth, 2, max))))
  }
  saveRDS(tree_out, cache_file)
  out <- c(out, tree_out)
  cat(format(Sys.time(), "%H:%M:%S"), "tree", rep_i, "of", n_trees,
      "done and cached\n"); flush.console()
}

stopifnot(length(out) > 0)
raw <- do.call(rbind, out)
stopifnot(is.data.frame(raw), nrow(raw) > 0)
write_csv(raw, sprintf("tables/blend_pnorm_identifiability_%s.csv", tag))

cat("\n== is p identifiable? ==\n")
cat("best p against the TRUTH, distribution:\n"); print(table(raw$p_truth))
cat("\nbest p chosen by CROSS-VALIDATION, distribution:\n"); print(table(raw$p_cv))
cat("\nCV picks the truth-optimal p in", round(100 * mean(raw$p_cv == raw$p_truth), 1), "% of subsets\n")
cat("mean spread of the truth surface across p (max over a, at each p):",
    round(mean(raw$spread_over_p), 4), "\n")
cat("\n== does tuning p help, or is fixing p = 2 as good? ==\n")
print(as.data.frame(raw %>% summarise(
  mean_r_oracle_both = mean(r_truth),
  mean_r_cv_tuning_both = mean(r_at_cv),
  mean_r_cv_tuning_a_only_p2 = mean(r_at_cv_p2),
  pct_tuning_p_better = mean(r_at_cv > r_at_cv_p2))), row.names = FALSE, digits = 4)
cat("\nDONE 28_blend_pnorm_identifiability\n")

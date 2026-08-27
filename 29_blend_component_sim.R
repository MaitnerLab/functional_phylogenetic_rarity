#' @note
#' Why do simulation and real data disagree about which tree belongs inside a blend?
#'
#' Script 24 asks, on real mammals, whether a blend built on the trait-scaled tree beats one built on
#' the dated tree. The answer there is NO: the rescaled component wins in 6.3 percent of 765 trait
#' subsets at each component's best weight, and 0.8 percent at the fixed weight Fig. 3 uses. (24's
#' summary table reported 0 percent, which was a dplyr shadowing bug, now fixed there.) Every
#' simulation we have says the opposite, and by a wide margin (about 88 percent of scenarios).
#'
#' The obvious explanation, that simulation scores against traits nobody measured whereas real data
#' can only score against measured traits, is already ruled out: restricting the existing simulation
#' output to frac_measured == 1, where the target contains no unmeasured traits, still favours the
#' rescaled component in 93 to 100 percent of cases. The advantage GROWS with coverage rather than
#' shrinking, which is the opposite of what that explanation predicts.
#'
#' Two things real traits have that simulated traits do not:
#'   NOISE  Simulated trait variance is generated entirely on the tree, so a tree rescaled by those
#'          traits can represent all of it. Real trait values carry species-specific variation that no
#'          phylogeny predicts. Ancestral reconstruction shrinks toward the phylogenetic expectation,
#'          so a rescaled tree cannot express that part, while the raw trait distances can. If this is
#'          the cause, the rescaled component's advantage should fall, and flip, as noise rises.
#'   RHO    Simulated traits are independent; the eight mammal traits have mean |r| = 0.69 and about
#'          1.8 effective dimensions. Redundancy may make the rescaled tree nearly a restatement of
#'          the trait distances it is blended with, leaving the dated tree as the only independent
#'          source in the mixture.
#'
#' Design mirrors 24 exactly so the comparison is like for like: target is nearest-neighbour
#' uniqueness over ALL n_total traits, the blend uses a subset, both components are scored at their
#' best weight on the same grid, and the objective is the correlation of blended nearest-neighbour
#' distinctiveness with that target.
#'
#'   AMONG  Every simulation so far gives all traits on a branch the SAME per-branch rate
#'          (among_trait_rho = 1), so a tree rescaled by two traits genuinely informs on the rates of
#'          the other six, and the rescaled component inherits that. Real traits are unlikely to share
#'          a rate pattern that tightly. If this is the cause, the rescaled component's advantage
#'          should fall as among_trait_rho drops toward independent per-trait rates.
#'
#' Usage: Rscript 29_blend_component_sim.R [n_reps] [n_tips] [subsets_per_k] [mode]
#'   mode "noise"    vary tip noise x trait redundancy   (default)
#'   mode "amongrate" vary among-trait rate correlation  (noise 0, redundancy 0; the engine's
#'                    among_trait_rho branch requires the lognormal clock and Brownian traits and
#'                    does not apply trait_cor, so the factors cannot be crossed)

suppressMessages({library(ape); library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")
source("R/simulate_incomplete_traits.R")
source("R/reduce_traits_pca.R")

args <- commandArgs(trailingOnly = TRUE)
n_reps  <- if (length(args) >= 1) as.integer(args[1]) else 15L
n_tips  <- if (length(args) >= 2) as.integer(args[2]) else 200L
per_k   <- if (length(args) >= 3) as.integer(args[3]) else 2L
mode    <- if (length(args) >= 4) args[4] else "noise"
cv_lo   <- if (length(args) >= 5) as.numeric(args[5]) else 0.1
cv_hi   <- if (length(args) >= 6) as.numeric(args[6]) else 1.5
stopifnot(mode %in% c("noise", "amongrate", "design"))
# Real taxa sit at rate CV 1.77 (mammals) and 3.10 (birds), tables/real_rate_cv.csv. The first runs
# drew CV on [0.1, 1.5], entirely BELOW the mammal value, which is why they did not reproduce the
# engine's numbers: the rescaled component's advantage rises steeply with rate heterogeneity.

a_grid  <- seq(0, 1, by = 0.125)                # matches 24
NOISE   <- if (mode == "noise") c(0, 0.25, 0.5, 0.75) else 0
RHO     <- if (mode == "noise") c(0, 0.69) else 0       # 0.69 = mean |r| of the eight mammal traits
AMONG   <- if (mode == "amongrate") c(1, 0.5, 0) else 1 # among-trait correlation of per-branch rates
# "design" mode asks whether the 88 percent figure from the main simulation engine survives the two
# design choices that separate it from the real-data comparison in 24: a pool of 16 traits rather
# than the 8 a mammal analyst has, and a functional space reduced to four PCA axes rather than the
# raw traits. 8 traits with no reduction is the real-data design.
# design mode contrasts the real-data design (8 raw traits, as script 24) with the engine design
# (16 traits reduced to 4 PCA axes) rather than crossing them, so the two cells are the two designs.
NTOTAL  <- if (mode == "design") c(8L, 16L) else 8L
PCAX    <- if (mode == "design") c(0L, 4L) else 0L
cache_dir <- "surrogacy_leave_k_out"; dir.create(cache_dir, showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

norm_max <- function(m) m / max(m)
nn_of <- function(D) { diag(D) <- Inf; apply(D, 1, min) }

# Rate heterogeneity is drawn uniformly on the CV scale, the axis of Fig. 2. The realized CV of an
# uncorrelated lognormal clock is sqrt(exp(sigma^2) - 1), so a target CV inverts exactly.
cv_to_sigma <- function(cv) sqrt(log(1 + cv^2))

one_cell <- function(rep_i, noise, rho, among, n_total, pcax) {
  set.seed(1000L * rep_i + round(1000 * noise) + round(10 * rho) + round(100 * among) + 7L * n_total + pcax)
  cv <- runif(1, cv_lo, cv_hi)
  sim <- simulate_incomplete_one(n_tips = n_tips, n_total = n_total, n_measured = n_total,
                                 sigma = cv_to_sigma(cv), trait_cor = rho,
                                 among_trait_rho = among)
  phy <- sim$time_tree                          # the dated tree a practitioner would hold
  X <- scale(sim$traits_full)
  # Non-phylogenetic tip variation: mix each standardized trait with independent noise, keeping unit
  # variance, so that `noise` is the share of tip variance the phylogeny cannot predict.
  if (noise > 0)
    X <- sqrt(1 - noise) * X + sqrt(noise) * matrix(rnorm(length(X)), nrow(X), ncol(X))
  X <- scale(X)
  rownames(X) <- phy$tip.label
  colnames(X) <- paste0("t", seq_len(n_total))
  td <- data.frame(species = rownames(X), X, check.names = FALSE)

  # The engine reduces both the target space and the measured space to leading PCA axes; 24 does not.
  red <- function(M) if (pcax > 0 && ncol(M) > pcax) reduce_traits_pca(M, n_axes = pcax) else M
  target <- nn_uniqueness(red(X))               # uniqueness over ALL traits, as in 24
  D_time <- norm_max(cophenetic.phylo(phy))
  subsets <- enumerate_subsets(n_total, max_per_k = per_k, seed = rep_i)

  do.call(rbind, lapply(subsets, function(S) {
    cols <- colnames(X)[S]
    ts <- traittree::scale_branches_multidimensional(
      tree = phy, traits = td[, c("species", cols), drop = FALSE])
    D_ts <- norm_max(cophenetic.phylo(ts))
    D_tr <- norm_max(as.matrix(stats::dist(red(X[, cols, drop = FALSE]))))
    bd <- vapply(a_grid, function(a) cor(nn_of(a * D_time + (1 - a) * D_tr), target), numeric(1))
    br <- vapply(a_grid, function(a) cor(nn_of(a * D_ts   + (1 - a) * D_tr), target), numeric(1))
    data.frame(rep = rep_i, noise = noise, rho = rho, among = among,
               n_total = n_total, pca_axes = pcax, rate_cv = sim$rate_cv,
               k = length(S), traits = paste(cols, collapse = "+"),
               best_dated = max(bd), best_rescaled = max(br),
               a_best_dated = a_grid[which.max(bd)], a_best_rescaled = a_grid[which.max(br)],
               same_weight_dated = bd[a_grid == 0.25], same_weight_rescaled = br[a_grid == 0.25],
               stringsAsFactors = FALSE)
  }))
}

res <- list()
for (rep_i in seq_len(n_reps)) for (noise in NOISE) for (rho in RHO) for (among in AMONG)
  for (nt in NTOTAL) for (px in PCAX) {
  tag <- sprintf("blendcompsim_r%03d_n%03d_p%02d_a%03d_t%02d_x%d_c%02d%02d", rep_i,
                 round(100 * noise), round(10 * rho), round(100 * among), nt, px,
                 round(10 * cv_lo), round(10 * cv_hi))
  f <- file.path(cache_dir, paste0(tag, ".rds"))
  if (file.exists(f)) { res[[tag]] <- readRDS(f); next }
  t0 <- Sys.time()
  out <- one_cell(rep_i, noise, rho, among, nt, px)
  saveRDS(out, f); res[[tag]] <- out
  cat(format(Sys.time(), "%H:%M:%S"), tag, "| mins",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 2), "\n"); flush.console()
}

raw <- do.call(rbind, res)
tagfile <- sprintf("%s_cv%g_%g", mode, cv_lo, cv_hi)
write_csv(raw, sprintf("tables/blend_component_sim_%s_raw.csv", tagfile))

# NOTE: the mean columns must NOT be named best_dated / best_rescaled. summarise() evaluates left to
# right and a summary column shadows the raw column of the same name, so a later comparison would be
# between two scalars and would return exactly 0 or 1. That bug has bitten this project twice.
summ <- raw %>% group_by(noise, rho, among, n_total, pca_axes) %>%
  summarise(n = n(),
            mean_dated = mean(best_dated), mean_rescaled = mean(best_rescaled),
            pct_rescaled_better = mean(best_rescaled > best_dated),
            pct_rescaled_better_same_weight = mean(same_weight_rescaled > same_weight_dated),
            median_a_dated = median(a_best_dated), median_a_rescaled = median(a_best_rescaled),
            .groups = "drop")
write_csv(summ, sprintf("tables/blend_component_sim_%s_summary.csv", tagfile))

cat("\n== does non-phylogenetic tip variation, or trait redundancy, flip which tree belongs in the blend? ==\n")
cat("(real mammals, script 24: pct_rescaled_better = 0 at every subset size)\n\n")
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("\nDONE 29_blend_component_sim\n")

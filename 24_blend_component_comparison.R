#' @note
#' Does branch rescaling add value INSIDE the blending framework?
#'
#' Scripts 22 and 23 established that blending distances (Cadotte, Albert & Walker 2013) beats
#' branch rescaling for species-level distinctiveness, whether the blend is used as a distance matrix
#' or turned into a UPGMA tree. That tests the two routes as rivals. This script tests them as
#' components, which is the question that actually decides what we can claim.
#'
#' A blend needs a phylogenetic component. The usual choice is patristic distance on the DATED tree.
#' We ask whether substituting patristic distance on the TRAIT-SCALED tree makes the blend better:
#'   blend_dated(a)     = a * D_time      + (1 - a) * D_traits
#'   blend_rescaled(a)  = a * D_traitscaled + (1 - a) * D_traits
#' If the rescaled version wins, rescaling contributes even when blending is the vehicle, and the
#' manuscript's contribution stands as an improvement to the best available approach rather than as
#' a rival to it. If the two tie, the phylogenetic component's units do not matter once traits are
#' blended in directly, which is a real and reportable limit on what rescaling buys.
#'
#' Same design as 22: every trait subset, scored against functional uniqueness on the FULL trait set,
#' complete cases only, all arms nearest-neighbour distinctiveness.
#' Usage: Rscript 24_blend_component_comparison.R [taxon] [n_trees] [max_species]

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
nn_of <- function(D) { diag(D) <- Inf; apply(D, 1, min) }

res <- list()
for (rep_i in seq_len(n_trees)) {
  f <- file.path(cache_dir, sprintf("%s_blendcomp%03d.rds", taxon, rep_i))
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
  target <- nn_uniqueness(mat_full)
  D_time <- norm_max(cophenetic.phylo(phy))

  rows <- lapply(subsets, function(S) {
    cols <- trait_cols[S]
    phy_s <- phy; phy_s$edge.length <- sqrt(rowSums(d2[, cols, drop = FALSE]))
    D_ts <- norm_max(cophenetic.phylo(phy_s))
    D_tr <- norm_max(as.matrix(stats::dist(mat_full[, cols, drop = FALSE])))

    bd <- vapply(a_grid, function(a) cor(nn_of(a * D_time + (1 - a) * D_tr), target), numeric(1))
    br <- vapply(a_grid, function(a) cor(nn_of(a * D_ts   + (1 - a) * D_tr), target), numeric(1))
    names(bd) <- sprintf("dated_a%03d", round(a_grid * 100))
    names(br) <- sprintf("rescaled_a%03d", round(a_grid * 100))

    data.frame(taxon = taxon, tree_rep = rep_i, k = length(S), n_species = length(keep),
               traits = paste(cols, collapse = "+"),
               best_dated = max(bd), best_rescaled = max(br),
               a_best_dated = a_grid[which.max(bd)], a_best_rescaled = a_grid[which.max(br)],
               as.list(bd), as.list(br), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  saveRDS(out, f); res[[rep_i]] <- out
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", rep_i, "of", n_trees,
      "| mins", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n"); flush.console()
}

raw <- do.call(rbind, res)
write_csv(raw, sprintf("tables/blend_component_%s_raw.csv", taxon))
# NOTE: the mean columns must NOT reuse the raw column names. summarise() evaluates left to right,
# so best_dated = mean(best_dated) shadows the raw column and every later reference sees the SCALAR
# mean. pct_rescaled_better was therefore comparing two numbers and returning exactly 0 or 1 for
# every group, which read as "the rescaled component never wins". The true value is 6.3 percent.
summ <- raw %>% group_by(taxon, k) %>%
  summarise(n = n(), mean_dated = mean(best_dated), mean_rescaled = mean(best_rescaled),
            pct_rescaled_better = mean(best_rescaled > best_dated),
            pct_rescaled_better_a25 = mean(rescaled_a025 > dated_a025),
            median_a_dated = median(a_best_dated), median_a_rescaled = median(a_best_rescaled),
            .groups = "drop")
write_csv(summ, sprintf("tables/blend_component_%s_summary.csv", taxon))
cat("\n== which phylogenetic component makes a better blend: dated tree or rescaled tree? ==\n\n")
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("\nDONE 24_blend_component_comparison\n")

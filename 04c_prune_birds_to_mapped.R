#' @note
#' Restrict every bird phylogeny and imputed trait table to the species that have range maps
#' (spatial_data/birds/bird_tidy/, built by 01_prep_spatial_data.R after the seabird exclusion), so
#' that the species-level bird analyses use the same species as the area-level analyses and as the
#' mammals, whose synthesis tree (02_prep_phylogenies.R) was built only for mapped species.
#'
#' The McTavish et al. bird tree is complete (11,017 tips). 10,048 of those tips have a range map; the
#' remaining 969 are excluded seabirds (320) and taxa, mostly recent splits, with no BirdLife polygon
#' under the 2023 taxonomy. Before this script, scripts 10, 21, 22, 30, 32, R/compute_full_edfu.R and
#' R/compute_real_rate_cv.R ran on all 11,017 tips.
#'
#' Trait-scaled branch lengths are NOT refitted. ape::keep.tip keeps each retained edge's inferred
#' phenotypic change and sums the two edges that meet at a collapsed internal node, so a few branches
#' are slightly longer than a refit on the pruned tree would give (triangle inequality); the Rphylopars
#' fit itself used the seabird trait records. Both points are stated in the Supplementary Methods.
#'
#' Full-tree originals are moved ONCE to *_full_tree and never overwritten, so the script is idempotent:
#' re-running it re-derives the pruned files from the archived originals.
#'
#' Run after 04 (and 04b) and before any species-level script:
#'   Rscript 04c_prune_birds_to_mapped.R

suppressMessages({library(ape); library(arrow); library(dplyr)})

mapped <- open_dataset("spatial_data/birds/bird_tidy/") %>% select(species) %>% distinct() %>%
  collect() %>% pull(species) %>% gsub(" ", "_", x = .)
cat("mapped bird species:", length(mapped), "\n")

archive_once <- function(path, arch){
  if(!file.exists(arch)){
    stopifnot(file.exists(path))
    stopifnot(file.rename(path, arch))
    cat("archived", path, "->", arch, "\n")
  }
  arch
}
prune_tree <- function(tr) keep.tip(tr, intersect(tr$tip.label, mapped))

# 1. time-scaled trees (one multiPhylo) ------------------------------------------------------------
arch <- archive_once("phylogenies/bird_trees.rds", "phylogenies/bird_trees_full_tree.rds")
full <- readRDS(arch)
pruned <- lapply(full, prune_tree); class(pruned) <- "multiPhylo"
ntip <- vapply(pruned, Ntip, integer(1)); stopifnot(length(unique(ntip)) == 1)
missing_from_tree <- setdiff(mapped, full[[1]]$tip.label)
cat("time trees:", Ntip(full[[1]]), "->", ntip[1], "tips x", length(pruned), "trees;",
    length(missing_from_tree), "mapped species absent from the tree:", paste(missing_from_tree, collapse = ", "), "\n")
saveRDS(pruned, "phylogenies/bird_trees.rds")
rm(full, pruned); invisible(gc())

# 2. trait-scaled trees and 3. imputed, standardized trait tables, per trait set -----------------
for(ts in c("unique", "shared")){
  d <- sprintf("phylogenies/output/%s_traits/birds", ts)
  a <- archive_once(d, paste0(d, "_full_tree")); dir.create(d, showWarnings = FALSE)
  for(f in list.files(a, pattern = "\\.tre$")){
    out <- file.path(d, f); if(file.exists(out)) next
    write.tree(prune_tree(read.tree(file.path(a, f))), out)
  }
  cat(ts, "trait-scaled trees pruned:", length(list.files(d, pattern = "\\.tre$")), "\n")

  d <- sprintf("trait_data/output/%s_traits/birds", ts)
  a <- archive_once(d, paste0(d, "_full_tree")); dir.create(d, showWarnings = FALSE)
  for(f in list.files(a, pattern = "\\.rds$")){
    out <- file.path(d, f); if(file.exists(out)) next
    m <- readRDS(file.path(a, f)); saveRDS(m[rownames(m) %in% mapped, , drop = FALSE], out)
  }
  cat(ts, "imputed trait tables pruned:", length(list.files(d, pattern = "\\.rds$")), "\n")
}

# 4. check ---------------------------------------------------------------------------------------
chk_t <- read.tree("phylogenies/output/unique_traits/birds/birds_unique_traits1.tre")
chk_m <- readRDS("trait_data/output/unique_traits/birds/birds_unique_traits1.rds")
chk_p <- readRDS("phylogenies/bird_trees.rds")[[1]]
stopifnot(setequal(chk_t$tip.label, chk_p$tip.label), setequal(rownames(chk_m), chk_p$tip.label))
cat("check passed: time tree, trait-scaled tree and trait table share", Ntip(chk_p), "species\n")
cat("DONE 04c_prune_birds_to_mapped\n")

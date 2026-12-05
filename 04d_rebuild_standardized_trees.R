# Rebuild the trait-scaled trees that were fitted on UNSTANDARDIZED log10 traits.
#
# Until commit 9a986f1 (2026-01-31) R/rescale_multiphylo.R standardized a copy of the trait table but
# passed the unstandardized one to the rescaling, and script 04 skips trees that already exist, so the
# trees built before that date were never rebuilt: bird unique traits, bird shared traits and mammal
# shared traits (the mammal unique-trait trees were rebuilt, standardized, by 04b). On 2026-12-04 the
# old outputs of the three affected sets were moved aside, unchanged, to
#   phylogenies/output/<set>_traits/<taxon>_unstandardized      (and birds_full_tree_unstandardized)
#   trait_data/output/<set>_traits/<taxon>_unstandardized       (and birds_full_tree_unstandardized)
# and this script refilled the original folders.
#
# Identical procedure and file names to script 04 / rescale_multiphylo as they are now (log10, z-score
# each trait, one Rphylopars fit per replicate tree, imputed tip traits saved alongside), over an
# explicit RANGE of tree indices. From a clean clone script 04 does the same thing and this script
# finds nothing to do. RESUMABLE: a tree is skipped when both its outputs exist; outputs are written
# to a temporary name and renamed, so a killed run never leaves a half-written file.
#
# Birds are fitted on the complete tree (phylogenies/bird_trees_full_tree.rds) into the
# birds_full_tree folders; run 04c_prune_birds_to_mapped.R afterwards to derive the pruned sets.
#
# Lumped bird species: when this rebuild was planned the bird unique-trait table had 362 species
# with two or more rows (AVONET taxa merged under one name), and the old bird trees were fitted
# with the within-species error model that Rphylopars estimates from such rows. 03_prep_traits.R
# now writes one row per species (geometric mean), so the table reaching this script has no
# repeated rows and the `lumped` argument is not needed. It is kept so that the script still works
# on a table with repeated rows (trait_data/unique_traits/birds_with_repeated_rows.rds):
#   mean   one row per species (mean of its log10 values); no within-species error model
#   error  rows passed as they are, so Rphylopars fits a within-species error model
#
# Usage: Rscript 04d_rebuild_standardized_trees.R <mammals_shared|birds_shared|birds_unique> [from=1] [to=100] [lumped]
suppressMessages({ library(ape); library(traittree); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
set  <- args[1]
from <- if(length(args) >= 2) as.integer(args[2]) else 1L
to   <- if(length(args) >= 3) as.integer(args[3]) else 100L
lumped <- if(length(args) >= 4) args[4] else NA_character_
stopifnot(set %in% c("mammals_shared", "birds_shared", "birds_unique"))
say <- function(...) { cat(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), ..., "\n"); flush.console() }

taxon <- sub("_.*", "", set); trait_set <- sub(".*_", "", set)
trees <- readRDS(if(taxon == "birds") "phylogenies/bird_trees_full_tree.rds" else "phylogenies/mammal_trees.rds")
trees <- trees[from:to]; invisible(gc())      # keep only this worker's trees in memory

if(trait_set == "shared"){
  traits <- readRDS("trait_data/shared_traits/shared_traits.rds") %>%
    mutate(adult_body_mass_g = log10(adult_body_mass_g),
           litter_or_clutch_size_n = log10(litter_or_clutch_size_n))
} else {
  traits <- readRDS("trait_data/unique_traits/birds.rds") %>%
    mutate(Beak.Depth = log10(Beak.Depth),
           Beak.Length_Culmen = log10(Beak.Length_Culmen),
           Hand.Wing.Index = log10(Hand.Wing.Index),
           Mass = log10(Mass),
           Tail.Length = log10(Tail.Length),
           Tarsus.Length = log10(Tarsus.Length),
           Wing.Length = log10(Wing.Length))
}
traits <- traits %>% rename(species = 1) %>% mutate(species = gsub(" ", "_", species))
if(anyDuplicated(traits$species)){
  if(is.na(lumped) || !lumped %in% c("mean", "error"))
    stop("this trait table has species with repeated rows: give the 4th argument, 'mean' or 'error'")
  if(lumped == "mean")
    traits <- traits %>% group_by(species) %>%
      summarise(across(everything(), ~ if(all(is.na(.x))) NA_real_ else mean(.x, na.rm = TRUE)), .groups = "drop") %>%
      as.data.frame()
}
say("set", set, "| trees", from, "to", to, "| trait rows", nrow(traits), "| species with repeated rows",
    sum(table(traits$species) > 1), "| lumped =", lumped, "| traittree", as.character(packageVersion("traittree")))

sub_dir <- if(taxon == "birds") "birds_full_tree" else taxon
output_folder        <- sprintf("phylogenies/output/%s_traits/%s", trait_set, sub_dir)
output_traits_folder <- sprintf("trait_data/output/%s_traits/%s", trait_set, sub_dir)
base_name <- sprintf("%s_%s_traits", taxon, trait_set)
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(output_traits_folder, recursive = TRUE, showWarnings = FALSE)

for(i in from:to){
  tf <- file.path(output_folder, paste0(base_name, i, ".tre"))
  qf <- file.path(output_traits_folder, paste0(base_name, i, ".rds"))
  if(file.exists(tf) && file.exists(qf)){ say("tree", i, "already done, skipping"); next }
  t0 <- Sys.time()
  phy_i <- trees[[i - from + 1L]]          # the subset above starts at `from`
  traits_i <- traits %>% filter(species %in% phy_i$tip.label)
  traits_i[2:ncol(traits_i)] <- scale(traits_i[2:ncol(traits_i)], center = TRUE, scale = TRUE)
  scaled <- traittree::scale_branches_multidimensional(tree = phy_i, traits = traits_i, rate = FALSE, return_traits = TRUE)
  stopifnot(all(is.finite(scaled$tree$edge.length)), setequal(scaled$tree$tip.label, phy_i$tip.label))
  tmp_t <- paste0(tf, ".tmp", Sys.getpid()); tmp_q <- paste0(qf, ".tmp", Sys.getpid())
  write.tree(phy = scaled$tree, file = tmp_t); saveRDS(scaled$traits, file = tmp_q)
  stopifnot(file.rename(tmp_q, qf), file.rename(tmp_t, tf))
  say("tree", i, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min")
  rm(scaled); invisible(gc())
}
say("DONE", set, "range", from, "to", to)

# Re-run the MAMMAL unique-trait rescaling (script 04, Part 2, mammals) after the longevity
# correction in 03_prep_traits.R / R/correct_longevity.R. Identical procedure and file names to
# rescale_multiphylo (one Rphylopars fit per replicate tree, imputed traits saved alongside), but
# over an explicit RANGE of tree indices so several processes can share the 100 trees on disjoint
# ranges. RESUMABLE: a tree is skipped when both its outputs already exist.
# Usage: Rscript 04b_rerun_mammal_unique_trees.R <from> <to>      e.g.  1 50  and  51 100
suppressMessages({ library(ape); library(traittree); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
from <- if(length(args) >= 1) as.integer(args[1]) else 1L
to   <- if(length(args) >= 2) as.integer(args[2]) else 100L

mammal_trees  <- readRDS("phylogenies/mammal_trees.rds")
# keep only this worker's trees: the full 100-tree multiphylo is ~1 GB, and holding it in every
# worker is what prevents running several workers side by side on this machine
mammal_trees  <- mammal_trees[from:to]; invisible(gc())
mammal_traits <- readRDS("trait_data/unique_traits/mammals.rds") %>%       # corrected table
  mutate(adult_body_mass_g = log10(adult_body_mass_g),
         litter_or_clutch_size_n = log10(litter_or_clutch_size_n),
         adult_svl_cm  = log10(adult_svl_cm),
         female_maturity_d = log10(female_maturity_d),
         gestation_d = log10(gestation_d),
         litters_or_clutches_per_y = log10(litters_or_clutches_per_y),
         longevity_y = log10(longevity_y),
         weaning_d = log10(weaning_d))

output_folder <- "phylogenies/output/unique_traits/mammals"; base_name <- "mammals_unique_traits"
output_traits_folder <- "trait_data/output/unique_traits/mammals"; traits_base_name <- "mammals_unique_traits"
dir.create(output_folder, recursive = TRUE, showWarnings = FALSE)
dir.create(output_traits_folder, recursive = TRUE, showWarnings = FALSE)

for(i in from:to){
  tf <- file.path(output_folder, paste0(base_name, i, ".tre"))
  qf <- file.path(output_traits_folder, paste0(traits_base_name, i, ".rds"))
  if(file.exists(tf) && file.exists(qf)){ cat(format(Sys.time(), "%H:%M:%S"), "tree", i, "already done, skipping\n"); next }
  t0 <- Sys.time()
  phy_i <- mammal_trees[[i - from + 1L]]          # subset above starts at `from`
  traits_i <- mammal_traits %>% rename(species = 1) %>%
    mutate(species = gsub(" ", "_", species)) %>% filter(species %in% phy_i$tip.label)
  traits_i[2:ncol(traits_i)] <- scale(traits_i[2:ncol(traits_i)], center = TRUE, scale = TRUE)
  scaled <- traittree::scale_branches_multidimensional(tree = phy_i, traits = traits_i, rate = FALSE, return_traits = TRUE)
  write.tree(phy = scaled$tree, file = tf)
  saveRDS(scaled$traits, file = qf)
  cat(format(Sys.time(), "%H:%M:%S"), "tree", i, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
  flush.console()
}
cat("DONE range", from, "to", to, "\n")

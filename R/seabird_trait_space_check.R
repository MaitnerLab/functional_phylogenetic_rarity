# Are the excluded seabirds outliers in the bird trait space? (Supplementary Methods, "Range processing".)
#
# The trait-scaled bird trees were fitted on the complete phylogeny (11,017 tips) and then pruned to the 10,048
# mapped species (04c_prune_birds_to_mapped.R), so the fit used the seabird trait records. This script measures
# how far the seabirds sit from the other birds in the standardized trait space the fit used: their share of the
# vertices of the convex hull of all species (first four principal axes, the space of the functional-richness
# analyses), how much that hull shrinks when they are removed, and whether any seabird lies outside the range of
# the other birds on a trait or on a principal axis.
#
# Seabirds are the tips in the groups that 01_prep_spatial_data.R removes from the range maps (penguins,
# tropicbirds, tubenoses, gannets and boobies, frigatebirds, cormorants, pelicans, gulls and terns, skuas, auks
# and phalaropes), identified here from the clootl 2023 taxonomy of the tree tips.
#
# Input : trait_data/output/unique_traits/birds_full_tree/birds_unique_traits<i>.rds (imputed, standardized, all tips)
# Output: tables/seabird_trait_space_check.csv (one row per replicate) and a printed summary
# Usage : Rscript R/seabird_trait_space_check.R [n replicates = 20]
suppressMessages({ library(clootl); library(geometry) })
args <- commandArgs(trailingOnly = TRUE); nrep <- if(length(args)) as.integer(args[1]) else 20L
n_axes <- 4
tax <- clootl::taxonomyGet(taxonomy_year = 2023)
tax$tip <- gsub(" ", "_", tax$SCI_NAME)
sea_orders   <- c("Sphenisciformes", "Phaethontiformes", "Procellariiformes")
sea_families <- c("Sulidae", "Fregatidae", "Phalacrocoracidae", "Pelecanidae", "Laridae", "Stercorariidae", "Alcidae")
fam <- sub(" .*$", "", tax$FAMILY)                       # "Laridae (Gulls, Terns, and Skimmers)" -> "Laridae"
is_sea <- tolower(tax$ORDER1) %in% tolower(sea_orders) | fam %in% sea_families | grepl("^(Phalaropus|Steganopus)_", tax$tip)
seabirds <- tax$tip[is_sea]
mapped <- gsub(" ", "_", unique(dplyr::pull(dplyr::collect(dplyr::distinct(dplyr::select(arrow::open_dataset("spatial_data/birds/bird_tidy/"), species))), species)))
out <- NULL
for(i in seq_len(nrep)){
  x <- as.matrix(readRDS(sprintf("trait_data/output/unique_traits/birds_full_tree/birds_unique_traits%d.rds", i)))
  sea <- rownames(x) %in% seabirds
  pc <- prcomp(x, center = TRUE, scale. = FALSE)$x[, seq_len(n_axes)]
  v <- unique(as.vector(geometry::convhulln(pc)))
  outside <- function(m) apply(m, 2, function(z){ r <- range(z[!sea]); z < r[1] | z > r[2] })
  o_tr <- outside(x); o_pc <- outside(pc)
  out <- rbind(out, data.frame(replicate = i, n_species = nrow(x), n_seabirds = sum(sea), n_seabirds_mapped = sum(rownames(x)[sea] %in% mapped),
    pct_species_seabirds = 100 * mean(sea), n_hull_vertices = length(v), n_hull_vertices_seabirds = sum(sea[v]),
    pct_hull_vertices_seabirds = 100 * mean(sea[v]),
    pct_hull_volume_lost_without_seabirds = 100 * (1 - geometry::convhulln(pc[!sea, ], "FA")$vol / geometry::convhulln(pc, "FA")$vol),
    n_seabirds_outside_any_trait = sum(rowSums(o_tr[sea, , drop = FALSE]) > 0), traits_exceeded = paste(colnames(x)[colSums(o_tr[sea, , drop = FALSE]) > 0], collapse = ";"),
    n_seabirds_outside_any_axis = sum(rowSums(o_pc[sea, , drop = FALSE]) > 0),
    median_abs_z_seabirds = median(abs(x[sea, ])), median_abs_z_others = median(abs(x[!sea, ]))))
  cat(sprintf("rep %2d: seabirds %d of %d (%.1f%%), hull vertices %d of %d (%.1f%%), outside a trait range %d, outside an axis range %d\n",
              i, sum(sea), nrow(x), 100 * mean(sea), sum(sea[v]), length(v), 100 * mean(sea[v]), tail(out$n_seabirds_outside_any_trait, 1), tail(out$n_seabirds_outside_any_axis, 1))); flush.console()
}
write.csv(out, "tables/seabird_trait_space_check.csv", row.names = FALSE)
cat(sprintf("\nseabirds: %d tips (%.1f%% of %d); share of hull vertices: median %.1f%% (range %.1f to %.1f) over %d replicates\n",
            out$n_seabirds[1], out$pct_species_seabirds[1], out$n_species[1], median(out$pct_hull_vertices_seabirds),
            min(out$pct_hull_vertices_seabirds), max(out$pct_hull_vertices_seabirds), nrow(out)))
cat(sprintf("hull volume lost without seabirds: median %.1f%%; seabirds outside the range of the other birds on any trait: %d (%s), on any axis: %d\n",
            median(out$pct_hull_volume_lost_without_seabirds), out$n_seabirds_outside_any_trait[1], out$traits_exceeded[1], out$n_seabirds_outside_any_axis[1]))
cat("wrote tables/seabird_trait_space_check.csv\n")

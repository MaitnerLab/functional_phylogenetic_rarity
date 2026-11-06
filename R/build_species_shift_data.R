# Species-level table for the "how species priorities change between trees" figure candidates
# (P. Roehrdanz, Oct 2026). One row per species with a range: evolutionary distinctiveness on both trees
# (species means over 20 replicate trees, unique trait sets, tables/full_edfu.csv), ranks and percentiles
# on each tree, functional uniqueness, range size (100 km cells) and the species' modal continent (the
# continent holding most of its cells, cell centres assigned to the nearest country polygon).
# Writes tables/species_shift.csv.
suppressMessages({ library(ape); library(Matrix); library(dplyr); library(terra); library(sf); library(readr) })
source("R/build_cbs.R")
template <- terra::rast("spatial_data/template/template.tif")
land <- sf::st_transform(rnaturalearth::ne_countries(scale = "medium", returnclass = "sf"), terra::crs(template))
land <- land[land$continent != "Seven seas (open ocean)", ]
cont_of_cells <- function(cells){
  pts <- sf::st_as_sf(as.data.frame(terra::xyFromCell(template, cells)), coords = c("x", "y"), crs = sf::st_crs(land))
  as.character(land$continent[sf::st_nearest_feature(pts, land)]) }
ed <- read.csv("tables/full_edfu.csv", stringsAsFactors = FALSE) %>% filter(trait_set == "unique")
cfg <- list(Mammals = list(occ = "spatial_data/mammals/mammal_tidy/", tr = "phylogenies/output/unique_traits/mammals/mammals_unique_traits1.tre"),
            Birds   = list(occ = "spatial_data/birds/bird_tidy/",     tr = "phylogenies/output/unique_traits/birds/birds_unique_traits1.tre"))
out <- NULL
for(tx in names(cfg)){
  cbs <- build_cbs(cfg[[tx]]$occ, tree_tips = read.tree(cfg[[tx]]$tr)$tip.label, min_coverage = 0.01)
  cont <- cont_of_cells(as.integer(cbs$cells)); levs <- sort(unique(cont))
  ind <- Matrix::sparseMatrix(i = seq_along(cont), j = match(cont, levs), x = 1, dims = c(length(cont), length(levs)))
  cc <- as.matrix(Matrix::t(cbs$matrix) %*% ind)                   # species x continent cell counts
  modal <- levs[max.col(cc, ties.method = "first")]; share <- apply(cc, 1, max) / rowSums(cc)
  d <- ed[ed$taxon == tx, ] %>% transmute(taxon, species, ed_time, ed_trait, fu)
  d$range_cells <- as.numeric(Matrix::colSums(cbs$matrix))[match(d$species, cbs$species)]
  d$continent <- modal[match(d$species, cbs$species)]; d$continent_share <- share[match(d$species, cbs$species)]
  d <- d %>% filter(!is.na(range_cells)) %>%
    arrange(desc(ed_time), species) %>% mutate(rank_time = row_number()) %>%
    arrange(desc(ed_trait), species) %>% mutate(rank_trait = row_number()) %>% arrange(species) %>%
    mutate(
           pct_time = 100 * (1 - (rank_time - 1) / n()), pct_trait = 100 * (1 - (rank_trait - 1) / n()),
           log_ratio = log10(ed_trait) - log10(ed_time))
  cat(tx, ": ", nrow(d), " species with ranges; continents: ", paste(names(table(d$continent)), table(d$continent), collapse = ", "), "\n", sep = "")
  out <- bind_rows(out, d)
}
# taxonomy and common names from the Amniote database (class, order, family, common_name; 2015 taxonomy, so a
# minority of names do not match), and the zero-branch flag: species with no trait record sit at their parent
# node on the trait-scaled tree and have a terminal branch of exactly zero (Methods)
am <- read.csv("trait_data/Amniote_trait_db/Data_Files/Amniote_Database_Aug_2015.csv", stringsAsFactors = FALSE) %>%
  transmute(species = paste(genus, species, sep = "_"), order, family, common_name = ifelse(common_name %in% c("", "NA"), NA, common_name)) %>% distinct(species, .keep_all = TRUE)
out <- out %>% left_join(am, by = "species")
zb <- c(readLines("tables/zero_branch_species_mammals.txt"), readLines("tables/zero_branch_species_birds.txt"))
out$no_trait_record <- out$species %in% zb
# how many of the class's traits are actually recorded for each species (before imputation), so that example
# species can be restricted to well-measured ones: a species with one recorded trait sits where imputation put it
nrec <- bind_rows(lapply(c("mammals", "birds"), function(tx){ m <- readRDS(sprintf("trait_data/unique_traits/%s.rds", tx))
  num <- names(m)[sapply(m, is.numeric)]; data.frame(species = gsub(" ", "_", m$scientific_name), n_traits_recorded = rowSums(!is.na(m[, num])), n_traits_total = length(num)) }))
out <- out %>% left_join(nrec %>% distinct(species, .keep_all = TRUE), by = "species")
out$n_traits_recorded[is.na(out$n_traits_recorded)] <- 0
cat("taxonomy matched:", round(100 * mean(!is.na(out$order)), 1), "percent of species; common names:", round(100 * mean(!is.na(out$common_name)), 1), "percent; no trait record:", sum(out$no_trait_record), "
")
write.csv(out, "tables/species_shift.csv", row.names = FALSE)
cat("wrote tables/species_shift.csv\n")

# Top-priority species (W. Pearse #23): Table 1 (top 10 per class, main text) and Supplementary
# Table S15 (top 100), ranked by trait-scaled evolutionary distinctiveness (fair proportion) on the
# full imputed phylogeny, with the species' rank on the dated tree and its functional uniqueness;
# plus maps of where the top-100 species occur under each tree (number of top-100 species per
# 100 km cell). Input: tables/full_edfu.csv (R/compute_full_edfu.R; mammals must be refreshed after
# the longevity correction) and the tidy occurrence parquet used by every spatial analysis.
# Usage: Rscript R/build_table1_species_maps.R table <mammals|birds>   |   Rscript ... combine   |   Rscript ... map
suppressMessages({ library(dplyr); library(arrow); library(terra) })
args <- commandArgs(trailingOnly = TRUE); mode <- args[1]
occ_dir <- c(mammals = "spatial_data/mammals/mammal_tidy/", birds = "spatial_data/birds/bird_tidy/")

if(mode == "sidebyside"){   # top 10 under each tree side by side: taxon, rank, species on the dated tree, species on the trait-scaled tree
  d <- read.csv("tables/full_edfu.csv") %>% filter(trait_set == "unique") %>% group_by(taxon) %>%
    mutate(rank_trait = rank(-ed_trait, ties.method = "first"), rank_time = rank(-ed_time, ties.method = "first")) %>% ungroup()
  n_top <- if(length(args) >= 2) as.integer(args[2]) else 10L
  out <- bind_rows(lapply(c("Mammals", "Birds"), function(tx){
    di <- d %>% filter(taxon == tx); tt <- di %>% filter(rank_time <= n_top) %>% arrange(rank_time); tr <- di %>% filter(rank_trait <= n_top) %>% arrange(rank_trait)
    both <- intersect(tt$species, tr$species)   # species in both top lists are marked with an asterisk
    mark <- function(s) ifelse(s %in% both, paste0(gsub("_", " ", s), "*"), gsub("_", " ", s))
    data.frame(taxon = tx, rank = seq_len(n_top), dated_phylogeny = mark(tt$species), trait_scaled_phylogeny = mark(tr$species), stringsAsFactors = FALSE) }))
  # top 10 is main-text Table 1; any larger list is Supplementary Table S15
  fn <- if(n_top <= 10) sprintf("tables/Table1_side_by_side_top%d.csv", n_top) else sprintf("tables/TableS15_side_by_side_top%d.csv", n_top)
  write.csv(out, fn, row.names = FALSE); cat("wrote", fn, "
"); print(out, row.names = FALSE); quit(save = "no")
}

if(mode == "combine"){   # one Table 1 (top 10 per class) and one Supplementary Table S15 (top 100 per class)
  for(tb in c("Table1_top10", "TableS15_top100")){
    out <- bind_rows(lapply(c("mammals", "birds"), function(tx) read.csv(sprintf("tables/%s_%s.csv", tb, tx), stringsAsFactors = FALSE)))
    write.csv(out, sprintf("tables/%s.csv", tb), row.names = FALSE); cat("wrote tables/", tb, ".csv (", nrow(out), " rows)\n", sep = "")
  }
  cat("top-100 species per class present in both trees' top 100: ")
  s15 <- read.csv("tables/TableS15_top100.csv"); print(tapply(s15$rank_time <= 100, s15$taxon, sum))
  quit(save = "no")
}

if(mode == "table"){
  taxon <- args[2]; Tax <- tools::toTitleCase(taxon)
  d <- read.csv("tables/full_edfu.csv") %>% filter(trait_set == "unique", taxon == Tax) %>%
    mutate(rank_trait = rank(-ed_trait, ties.method = "min"), rank_time = rank(-ed_time, ties.method = "min"),
           in_both_top100 = rank_trait <= 100 & rank_time <= 100) %>% arrange(rank_trait)
  top <- d %>% filter(rank_trait <= 100) %>%
    transmute(taxon = Tax, rank_trait, species = gsub("_", " ", species), ED_trait = round(ed_trait, 3),
              rank_time, rank_change = rank_time - rank_trait, functional_uniqueness = round(fu, 3))
  write.csv(top, sprintf("tables/TableS15_top100_%s.csv", taxon), row.names = FALSE)
  write.csv(head(top, 10), sprintf("tables/Table1_top10_%s.csv", taxon), row.names = FALSE)
  cat(Tax, ": top-100 overlap with dated tree =", sum(d$in_both_top100), "/ 100\n")
  print(head(top, 10), row.names = FALSE)
  # where the top-100 species under each tree occur: number of those species per cell
  sp_trait <- d$species[d$rank_trait <= 100]; sp_time <- d$species[d$rank_time <= 100]
  occ <- open_dataset(occ_dir[[taxon]]) %>% filter(layer >= 0.01) %>% select(species, cell) %>% collect() %>%
    mutate(species = gsub(" ", "_", species)) %>% distinct()
  cnt <- bind_rows(occ %>% filter(species %in% sp_trait) %>% count(cell, name = "n") %>% mutate(tree = "trait"),
                   occ %>% filter(species %in% sp_time)  %>% count(cell, name = "n") %>% mutate(tree = "time"))
  write.csv(cnt, sprintf("tables/top100_species_cells_%s.csv", taxon), row.names = FALSE)
  cat("cells holding >=1 top-100 species: trait", sum(cnt$tree == "trait"), " time", sum(cnt$tree == "time"), "\n")
  quit(save = "no")
}

# ---- map: all classes with a cells table ----
suppressMessages({ library(ggplot2); library(tidyterra); library(sf); library(patchwork) })
template <- terra::rast("spatial_data/template/template.tif")
land <- tryCatch(sf::st_transform(rnaturalearth::ne_countries(scale = "small", returnclass = "sf"), terra::crs(template)), error = function(e) NULL)
# one colour scale for every panel, so classes and trees are comparable by eye
have0 <- c("mammals", "birds")[file.exists(sprintf("tables/top100_species_cells_%s.csv", c("mammals", "birds")))]
nmax <- max(sapply(have0, function(tx) max(read.csv(sprintf("tables/top100_species_cells_%s.csv", tx))$n)))
panel <- function(taxon, tree, tag){
  cnt <- read.csv(sprintf("tables/top100_species_cells_%s.csv", taxon)) %>% filter(tree == !!tree)
  r <- template; r[] <- NA; r[cnt$cell] <- cnt$n
  p <- ggplot(); if(!is.null(land)) p <- p + geom_sf(data = land, fill = "grey96", colour = "grey70", linewidth = 0.15)
  p + geom_spatraster(data = r) +
    scale_fill_viridis_c(na.value = NA, name = "top-100 species per cell", trans = "sqrt", limits = c(1, nmax)) +
    labs(tag = tag, title = sprintf("%s, %s-scaled tree", tools::toTitleCase(taxon), tree)) +
    theme_void(base_size = 10) + theme(legend.position = "bottom", plot.title = element_text(size = 9.5))
}
have <- c("mammals", "birds")[file.exists(sprintf("tables/top100_species_cells_%s.csv", c("mammals", "birds")))]
ps <- list(); k <- 0
for(tx in have) for(tr in c("trait", "time")){ k <- k + 1; ps[[k]] <- panel(tx, tr, letters[k]) }
fig <- wrap_plots(ps, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
h <- 4 * length(have)
ggsave("figures/Fig_top_species_maps.png", fig, width = 10, height = h, dpi = 200)
ggsave("figures/Fig_top_species_maps.pdf", fig, width = 10, height = h)
cat("wrote figures/Fig_top_species_maps.png/.pdf for", paste(have, collapse = ", "), "\n")

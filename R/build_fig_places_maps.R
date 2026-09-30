# Priority-cell maps for "Which places to protect" (main-text replacement for the area-surrogacy
# chart, which moves to the SI; W. Pearse: "say the same thing with the maps").
#
# For each class, 100 km cells are selected by greedy complementarity to maximise Faith's PD on
# the time-scaled tree and on the trait-scaled tree, exactly as in the area-level surrogacy
# (script 11 / R/greedy_area_pd.R), for n_reps replicate trees. The cells chosen within the
# first top_frac of land area are that replicate's priority set; selection frequency across
# replicates gives a stable set (frequency >= 0.5). The richness baseline is the top_frac of
# cells by species richness (deterministic). The figure shows, per class, where the two trees
# AGREE (both), where only the trait-scaled tree selects (trait only) and where only the dated
# tree selects (time only), with richness-baseline cells outlined; overlap statistics for the
# text go to tables/places_priority_overlap.csv.
#
# Usage:  Rscript R/build_fig_places_maps.R compute <mammals|birds> [n_reps=10] [top_frac=0.05]
#         Rscript R/build_fig_places_maps.R plot [top_frac=0.05]
# compute writes tables/places_priority_<taxon>.csv (one row per cell); plot reads both classes.
suppressMessages({ library(ape); library(Matrix); library(dplyr); library(terra); library(readr) })
source("R/build_cbs.R"); source("R/greedy_area_pd.R")

args  <- commandArgs(trailingOnly = TRUE)
mode  <- if(length(args) >= 1) args[1] else "plot"

cfg <- list(
  mammals = list(occ = "spatial_data/mammals/mammal_tidy/", time = "phylogenies/mammal_trees.rds",
                 trait_dir = "phylogenies/output/unique_traits/mammals/"),
  birds   = list(occ = "spatial_data/birds/bird_tidy/",     time = "phylogenies/bird_trees.rds",
                 trait_dir = "phylogenies/output/unique_traits/birds/"))

# ---------------------------------------------------------------- compute --
if(mode == "compute"){
  taxon    <- args[2]; n_reps <- if(length(args) >= 3) as.integer(args[3]) else 10L
  top_frac <- if(length(args) >= 4) as.numeric(args[4]) else 0.05
  cf <- cfg[[taxon]]
  tf <- list.files(cf$trait_dir, full.names = TRUE); tf <- tf[endsWith(tf, ".tre")]
  tn <- parse_number(basename(tf)); tf <- tf[order(tn)]; tn <- sort(tn)
  reps <- tn[seq_len(min(n_reps, length(tn)))]
  time_trees <- readRDS(cf$time)

  t0 <- Sys.time()
  cbs <- build_cbs(cf$occ, tree_tips = read.tree(tf[1])$tip.label, min_coverage = 0.01)
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "cbs:", cbs$n_cells, "cells x", cbs$n_species, "species (",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min )\n"); flush.console()
  richness <- as.numeric(Matrix::rowSums(cbs$matrix))
  n_top    <- floor(top_frac * cbs$n_cells)

  cnt_time <- integer(cbs$n_cells); cnt_trait <- integer(cbs$n_cells); jac <- numeric(0)
  for(r in reps){
    t1 <- Sys.time()
    # fill_remaining = FALSE: keep only cells that ADD phylogenetic diversity. Once every branch is
    # covered the greedy would otherwise pad the order with unselected cells in raster order (needed
    # for the surrogacy curves, harmless there because it cancels between orders), which is not a
    # priority and would inflate agreement between the two trees.
    o_time  <- greedy_area_pd(time_trees[[r]], cbs, max_area_frac = top_frac, fill_remaining = FALSE)$order
    o_trait <- greedy_area_pd(read.tree(tf[which(tn == r)]), cbs, max_area_frac = top_frac, fill_remaining = FALSE)$order
    cnt_time[o_time] <- cnt_time[o_time] + 1L; cnt_trait[o_trait] <- cnt_trait[o_trait] + 1L
    jac <- c(jac, length(intersect(o_time, o_trait)) / length(union(o_time, o_trait)))
    nsel <- rbind(if(exists("nsel")) nsel else NULL, c(length(o_time), length(o_trait)))
    cat(format(Sys.time(), "%H:%M:%S"), taxon, "rep", r, "done in",
        round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), "min; cells adding PD: time",
        length(o_time), "trait", length(o_trait), "; Jaccard", round(tail(jac, 1), 3), "\n"); flush.console()
  }
  n_done <- length(reps)
  out <- data.frame(cell = as.integer(cbs$cells), richness = richness,
                    freq_time = cnt_time / n_done, freq_trait = cnt_trait / n_done,
                    rich_top = richness >= sort(richness, decreasing = TRUE)[n_top])
  write.csv(out, sprintf("tables/places_priority_%s.csv", taxon), row.names = FALSE)

  st <- out$freq_time >= 0.5; sr <- out$freq_trait >= 0.5
  ov <- data.frame(taxon = taxon, n_reps = n_done, top_frac = top_frac, n_cells = cbs$n_cells,
                   n_time = sum(st), n_trait = sum(sr), n_both = sum(st & sr),
                   pct_trait_also_time = round(100 * sum(st & sr) / sum(sr), 1),
                   jaccard_stable = round(sum(st & sr) / sum(st | sr), 3),
                   jaccard_per_rep_mean = round(mean(jac), 3),
                   pct_trait_in_richness_top = round(100 * mean(out$rich_top[sr]), 1),
                   pct_time_in_richness_top  = round(100 * mean(out$rich_top[st]), 1))
  print(ov)
  of <- "tables/places_priority_overlap.csv"
  prev <- if(file.exists(of)) read.csv(of) else NULL
  if(!is.null(prev)) prev <- prev[prev$taxon != taxon, ]
  write.csv(rbind(prev, ov), of, row.names = FALSE)
  cat("DONE compute", taxon, "\n"); quit(save = "no")
}

# ------------------------------------------------------------------- plot --
suppressMessages({ library(ggplot2); library(tidyterra); library(sf); library(patchwork) })
top_frac <- if(length(args) >= 2) as.numeric(args[2]) else 0.05
template <- terra::rast("spatial_data/template/template.tif")
land <- tryCatch(sf::st_transform(rnaturalearth::ne_countries(scale = "small", returnclass = "sf"),
                                  terra::crs(template)), error = function(e) NULL)
ov <- read.csv("tables/places_priority_overlap.csv")
cols <- c("Both trees" = "grey25", "Trait-scaled only" = "#FF4FA3", "Time-scaled only" = "#006D77")

panel <- function(taxon, tag){
  d <- read.csv(sprintf("tables/places_priority_%s.csv", taxon))
  st <- d$freq_time >= 0.5; sr <- d$freq_trait >= 0.5
  r <- template; r[] <- NA
  r[d$cell[st & sr]] <- 3L; r[d$cell[sr & !st]] <- 2L; r[d$cell[st & !sr]] <- 1L
  levels(r) <- data.frame(id = 1:3, class = c("Time-scaled only", "Trait-scaled only", "Both trees"))
  rich <- template; rich[] <- NA; rich[d$cell[d$rich_top]] <- 1L
  rich_sf <- sf::st_as_sf(terra::as.polygons(rich))
  o <- ov[ov$taxon == taxon, ]
  p <- ggplot()
  if(!is.null(land)) p <- p + geom_sf(data = land, fill = "grey96", colour = "grey70", linewidth = 0.15)
  p + geom_spatraster(data = r) +
    geom_sf(data = rich_sf, fill = NA, colour = "#E6C400", linewidth = 0.35) +
    scale_fill_manual(values = cols, na.value = NA, na.translate = FALSE, name = NULL) +
    # journal style: no results text inside the artwork; the overlap percentages are given in the legend
    labs(tag = tag, title = tools::toTitleCase(taxon)) +
    theme_void(base_size = 10) +
    theme(legend.position = "bottom", plot.title = element_text(size = 9.5, hjust = 0),
          plot.tag = element_text(face = "bold"))
}
# plot whichever classes have been computed (mammals wait for the corrected trait trees)
taxa <- c("mammals", "birds")
have <- taxa[file.exists(sprintf("tables/places_priority_%s.csv", taxa))]
if(!length(have)) stop("no tables/places_priority_<taxon>.csv found; run compute first")
panels <- Map(panel, have, letters[seq_along(have)])
fig <- if(length(panels) == 1) panels[[1]] else
  Reduce(`/`, panels) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
h <- 4.5 * length(panels)
ggsave("figures/Fig_places_maps.png", fig, width = 8.5, height = h, dpi = 200)
ggsave("figures/Fig_places_maps.pdf", fig, width = 8.5, height = h)
cat("wrote figures/Fig_places_maps.png/.pdf\n")

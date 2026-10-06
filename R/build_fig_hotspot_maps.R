# Hotspot maps: where phylogenetic diversity is highest under the time-scaled and the trait-scaled
# phylogeny, at several coverage levels (candidate main-text map, alternative to Fig. Y / Fig. Z).
#
# compute: per 100 km cell, Faith's PD and the richness-standardized index PDI (PhyloMeasures
#   pd.query, standardize = FALSE / TRUE) on the time-scaled and the trait-scaled tree, averaged over
#   n_reps replicate trees (same build_cbs community matrix as the gradient and places analyses;
#   mammals use the corrected trait trees). Writes tables/hotspot_pd_<taxon>.csv.
# plot: for each coverage level, the top X percent of cells by PD (or PDI) on each tree, drawn as two
#   translucent layers (teal = time-scaled, pink = trait-scaled) so that overlap shows as the mixed
#   colour; one panel per class (a mammals, b birds). Overlap statistics for the legends go to
#   tables/hotspot_overlap.csv. Aesthetics follow R/build_fig_places_maps.R.
#
# Usage:  Rscript R/build_fig_hotspot_maps.R compute <mammals|birds> [n_reps=10]
#         Rscript R/build_fig_hotspot_maps.R plot [metric=pd|pdi] [fracs=0.05,0.10,0.20] [alpha=0.55]
suppressMessages({ library(ape); library(Matrix); library(dplyr); library(terra); library(readr); library(PhyloMeasures) })
source("R/build_cbs.R"); source("R/palette.R")
args <- commandArgs(trailingOnly = TRUE); mode <- if(length(args) >= 1) args[1] else "plot"
cfg <- list(
  mammals = list(occ = "spatial_data/mammals/mammal_tidy/", time = "phylogenies/mammal_trees.rds", trait_dir = "phylogenies/output/unique_traits/mammals/"),
  birds   = list(occ = "spatial_data/birds/bird_tidy/",     time = "phylogenies/bird_trees.rds",   trait_dir = "phylogenies/output/unique_traits/birds/"))

# ---------------------------------------------------------------- compute --
if(mode == "compute"){
  taxon <- args[2]; n_reps <- if(length(args) >= 3) as.integer(args[3]) else 10L; cf <- cfg[[taxon]]
  tf <- list.files(cf$trait_dir, full.names = TRUE); tf <- tf[endsWith(tf, ".tre")]; tn <- parse_number(basename(tf))
  tf <- tf[order(tn)]; tn <- sort(tn); reps <- tn[seq_len(min(n_reps, length(tn)))]
  time_trees <- readRDS(cf$time)[reps]; invisible(gc())
  t0 <- Sys.time()
  cbs  <- build_cbs(cf$occ, tree_tips = time_trees[[1]]$tip.label, min_coverage = 0.01)
  comm <- as.matrix(cbs$matrix); storage.mode(comm) <- "integer"; cbs$matrix <- NULL; invisible(gc())
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "community matrix:", nrow(comm), "cells x", ncol(comm), "species (",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min )\n"); flush.console()
  pd_of <- function(tree){
    tr <- keep.tip(tree, intersect(tree$tip.label, colnames(comm))); cc <- comm[, tr$tip.label, drop = FALSE]
    list(pd = PhyloMeasures::pd.query(tr, cc, standardize = FALSE), pdi = PhyloMeasures::pd.query(tr, cc, standardize = TRUE)) }
  acc <- data.frame(cell = as.integer(cbs$cells), richness = as.integer(rowSums(comm)), pd_time = 0, pd_trait = 0, pdi_time = 0, pdi_trait = 0)
  for(k in seq_along(reps)){
    t1 <- Sys.time(); a <- pd_of(time_trees[[k]]); b <- pd_of(read.tree(tf[which(tn == reps[k])]))
    acc$pd_time <- acc$pd_time + a$pd; acc$pdi_time <- acc$pdi_time + a$pdi; acc$pd_trait <- acc$pd_trait + b$pd; acc$pdi_trait <- acc$pdi_trait + b$pdi
    cat(format(Sys.time(), "%H:%M:%S"), taxon, "rep", reps[k], "done in", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1), "min\n"); flush.console()
  }
  acc[, 3:6] <- acc[, 3:6] / length(reps); acc$n_reps <- length(reps)
  write.csv(acc, sprintf("tables/hotspot_pd_%s.csv", taxon), row.names = FALSE)
  cat("wrote tables/hotspot_pd_", taxon, ".csv; r(PD time, PD trait) =", round(cor(acc$pd_time, acc$pd_trait), 3),
      "; r(PDI time, PDI trait) =", round(cor(acc$pdi_time, acc$pdi_trait), 3), "\nDONE compute", taxon, "\n", sep = ""); quit(save = "no")
}

# ------------------------------------------------------------------- plot --
suppressMessages({ library(ggplot2); library(sf); library(patchwork) })
metric <- if(length(args) >= 2) args[2] else "pd"
fracs  <- if(length(args) >= 3) as.numeric(strsplit(args[3], ",")[[1]]) else c(0.05, 0.10, 0.20)
alpha  <- if(length(args) >= 4) as.numeric(args[4]) else 0.55
template <- terra::rast("spatial_data/template/template.tif")
land <- tryCatch(sf::st_transform(rnaturalearth::ne_countries(scale = "small", returnclass = "sf"), terra::crs(template)), error = function(e) NULL)
cols <- c("Time-scaled" = unname(PAL[["time"]]), "Trait-scaled" = unname(PAL[["trait"]]))
taxa <- c("mammals", "birds"); have <- taxa[file.exists(sprintf("tables/hotspot_pd_%s.csv", taxa))]
if(!length(have)) stop("no tables/hotspot_pd_<taxon>.csv found; run compute first")
to_sf <- function(cells){ r <- template; r[] <- NA; r[cells] <- 1L; sf::st_as_sf(terra::as.polygons(r, dissolve = TRUE)) }
ov <- NULL
panel <- function(taxon, frac, tag){
  d <- read.csv(sprintf("tables/hotspot_pd_%s.csv", taxon))
  vt <- d[[paste0(metric, "_time")]]; vr <- d[[paste0(metric, "_trait")]]
  ht <- vt >= quantile(vt, 1 - frac); hr <- vr >= quantile(vr, 1 - frac)
  ov <<- rbind(ov, data.frame(metric = metric, taxon = taxon, top_frac = frac, n_cells = nrow(d), n_time = sum(ht), n_trait = sum(hr), n_both = sum(ht & hr),
                              pct_trait_also_time = round(100 * sum(ht & hr) / sum(hr), 1), jaccard = round(sum(ht & hr) / sum(ht | hr), 3),
                              pct_time_in_richness_top = round(100 * mean(d$richness[ht] >= quantile(d$richness, 1 - frac)), 1),
                              pct_trait_in_richness_top = round(100 * mean(d$richness[hr] >= quantile(d$richness, 1 - frac)), 1)))
  st <- to_sf(d$cell[ht]); st$set <- "Time-scaled"; sr <- to_sf(d$cell[hr]); sr$set <- "Trait-scaled"
  p <- ggplot(); if(!is.null(land)) p <- p + geom_sf(data = land, fill = "grey96", colour = "grey70", linewidth = 0.15)
  p + geom_sf(data = st, aes(fill = set), colour = NA, alpha = alpha) + geom_sf(data = sr, aes(fill = set), colour = NA, alpha = alpha) +
    scale_fill_manual(values = cols, name = NULL, limits = names(cols)) +
    labs(tag = tag, title = tools::toTitleCase(taxon)) +
    theme_void(base_size = 10) + theme(legend.position = "bottom", plot.title = element_text(size = 9.5, hjust = 0), plot.tag = element_text(face = "bold"))
}
for(frac in fracs){
  panels <- Map(function(tx, tg) panel(tx, frac, tg), have, letters[seq_along(have)])
  fig <- if(length(panels) == 1) panels[[1]] else Reduce(`/`, panels) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  f <- sprintf("figures/Fig_hotspots_%s_top%02d", metric, round(100 * frac))
  ggsave(paste0(f, ".png"), fig, width = 8.5, height = 4.5 * length(panels), dpi = 200); ggsave(paste0(f, ".pdf"), fig, width = 8.5, height = 4.5 * length(panels))
  cat("wrote", f, ".png/.pdf\n")
}
of <- "tables/hotspot_overlap.csv"; prev <- if(file.exists(of)) read.csv(of) else NULL
if(!is.null(prev)) prev <- prev[!(prev$metric == metric & prev$top_frac %in% fracs), ]
write.csv(rbind(prev, ov), of, row.names = FALSE); print(ov, row.names = FALSE)

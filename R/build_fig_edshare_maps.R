# Candidate main-text "which places" maps (P. Roehrdanz, Oct 2026): instead of binary priority sets,
# show per-cell metrics under the time-scaled vs the trait-scaled tree and their ratio.
#
# compute <taxon> [n_reps=5]  -> tables/edshare_cells_<taxon>.csv, one row per 100 km cell:
#   share_time / share_trait : sum over species present of each species' SHARE of its tree's total
#       evolutionary distinctiveness (ED_i / sum ED, fair proportion, unique trait set, species means
#       over 20 replicate trees from tables/full_edfu.csv). The "summed ED" map of Safi et al. 2013
#       and Jetz et al. 2014, made unit-free so the two trees can be compared directly.
#   endem_time / endem_trait : the same with each species' share divided by its range size (number
#       of occupied cells), i.e. range-weighted ED (Cadotte & Davies 2010) summed per cell. Sums to
#       one over all cells for each tree.
#   prio_time / prio_trait   : continuous priority score from greedy complementarity (max Faith's PD,
#       R/greedy_area_pd.R, run until no cell adds PD, fill_remaining = FALSE): a cell selected at
#       step k of n gets (n - k + 1)/n, unselected cells 0, averaged over n_reps replicate trees
#       (Girardello et al. 2019 style priority-rank map). freq_* = selection frequency.
# plot -> figures/Fig_edshare_ratio.png (log2 ratio trait/time of the two share metrics per class).
#   Summary numbers for legends -> tables/edshare_summary.csv.
#
# Usage: Rscript R/build_fig_edshare_maps.R compute <mammals|birds> [n_reps=5]
#        Rscript R/build_fig_edshare_maps.R plot [min_richness=5] [clip_q=0.98]
suppressMessages({ library(ape); library(Matrix); library(dplyr); library(terra); library(readr) })
source("R/build_cbs.R"); source("R/greedy_area_pd.R"); source("R/palette.R")
args <- commandArgs(trailingOnly = TRUE); mode <- if(length(args) >= 1) args[1] else "plot"
cfg <- list(
  mammals = list(occ = "spatial_data/mammals/mammal_tidy/", time = "phylogenies/mammal_trees.rds", trait_dir = "phylogenies/output/unique_traits/mammals/"),
  birds   = list(occ = "spatial_data/birds/bird_tidy/",     time = "phylogenies/bird_trees.rds",   trait_dir = "phylogenies/output/unique_traits/birds/"))

# ---------------------------------------------------------------- compute --
if(mode == "compute"){
  tx <- args[2]; n_reps <- if(length(args) >= 3) as.integer(args[3]) else 5L; cf <- cfg[[tx]]
  tf <- list.files(cf$trait_dir, full.names = TRUE); tf <- tf[endsWith(tf, ".tre")]; tn <- parse_number(basename(tf))
  tf <- tf[order(tn)]; tn <- sort(tn); reps <- tn[seq_len(min(n_reps, length(tn)))]
  time_trees <- readRDS(cf$time)
  t0 <- Sys.time()
  cbs <- build_cbs(cf$occ, tree_tips = read.tree(tf[1])$tip.label, min_coverage = 0.01)
  cat(format(Sys.time(), "%H:%M:%S"), tx, "cbs:", cbs$n_cells, "cells x", cbs$n_species, "species (",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min )\n"); flush.console()
  richness   <- as.numeric(Matrix::rowSums(cbs$matrix))
  range_size <- as.numeric(Matrix::colSums(cbs$matrix))

  # --- ED shares (species means over replicate trees; denominators over ALL species of the class)
  ed <- read.csv("tables/full_edfu.csv", stringsAsFactors = FALSE)
  ed <- ed[ed$taxon == tools::toTitleCase(tx) & ed$trait_set == "unique", ]
  m  <- match(cbs$species, ed$species)
  cat("species with ranges but no ED record:", sum(is.na(m)), "of", cbs$n_species, "(given share 0)\n")
  s_time  <- ed$ed_time[m]  / sum(ed$ed_time);  s_time[is.na(s_time)]   <- 0
  s_trait <- ed$ed_trait[m] / sum(ed$ed_trait); s_trait[is.na(s_trait)] <- 0
  share_time  <- as.numeric(cbs$matrix %*% s_time);  share_trait <- as.numeric(cbs$matrix %*% s_trait)
  endem_time  <- as.numeric(cbs$matrix %*% (s_time / range_size)); endem_trait <- as.numeric(cbs$matrix %*% (s_trait / range_size))

  # --- continuous priority score from greedy complementarity, run to saturation
  prio_time <- numeric(cbs$n_cells); prio_trait <- numeric(cbs$n_cells)
  cnt_time  <- integer(cbs$n_cells); cnt_trait  <- integer(cbs$n_cells); nsel <- NULL
  score <- function(o){ n <- length(o); s <- numeric(cbs$n_cells); s[o] <- (n - seq_len(n) + 1) / n; s }
  for(r in reps){
    t1 <- Sys.time()
    o_time  <- greedy_area_pd(time_trees[[r]], cbs, max_area_frac = 1, fill_remaining = FALSE)$order
    o_trait <- greedy_area_pd(read.tree(tf[which(tn == r)]), cbs, max_area_frac = 1, fill_remaining = FALSE)$order
    prio_time <- prio_time + score(o_time); prio_trait <- prio_trait + score(o_trait)
    cnt_time[o_time] <- cnt_time[o_time] + 1L; cnt_trait[o_trait] <- cnt_trait[o_trait] + 1L
    nsel <- rbind(nsel, c(length(o_time), length(o_trait)))
    cat(format(Sys.time(), "%H:%M:%S"), tx, "rep", r, "done in", round(as.numeric(difftime(Sys.time(), t1, units = "mins")), 1),
        "min; cells to saturation: time", length(o_time), "trait", length(o_trait), "\n"); flush.console()
  }
  nd <- length(reps)
  out <- data.frame(cell = as.integer(cbs$cells), richness = richness,
                    share_time = share_time, share_trait = share_trait, endem_time = endem_time, endem_trait = endem_trait,
                    prio_time = prio_time / nd, prio_trait = prio_trait / nd, freq_time = cnt_time / nd, freq_trait = cnt_trait / nd,
                    n_reps = nd, nsel_time = mean(nsel[, 1]), nsel_trait = mean(nsel[, 2]))
  write.csv(out, sprintf("tables/edshare_cells_%s.csv", tx), row.names = FALSE)
  cat("wrote tables/edshare_cells_", tx, ".csv\nDONE compute ", tx, "\n", sep = ""); quit(save = "no")
}

# ------------------------------------------------------------------- plot --
suppressMessages({ library(ggplot2); library(tidyterra); library(sf); library(patchwork) })
min_rich <- if(length(args) >= 2) as.numeric(args[2]) else 5
clip_q   <- if(length(args) >= 3) as.numeric(args[3]) else 0.98
template <- terra::rast("spatial_data/template/template.tif")
land <- sf::st_transform(rnaturalearth::ne_countries(scale = "small", returnclass = "sf"), terra::crs(template))
taxa <- c("mammals", "birds"); have <- taxa[file.exists(sprintf("tables/edshare_cells_%s.csv", taxa))]
if(!length(have)) stop("no tables/edshare_cells_<taxon>.csv found; run compute first")

# continent of each template cell: nearest country polygon to the cell centre (so islands and coastal
# cells that the small-scale country layer does not cover are still assigned), for the region breakdown
land_c <- land[land$continent != "Seven seas (open ocean)", ]
cont_of <- function(cells){
  pts <- sf::st_as_sf(as.data.frame(terra::xyFromCell(template, cells)), coords = c("x", "y"), crs = sf::st_crs(land_c))
  as.character(land_c$continent[sf::st_nearest_feature(pts, land_c)])
}

to_sf <- function(cells){ r <- template; r[] <- NA; r[cells] <- 1L; sf::st_as_sf(terra::as.polygons(r, dissolve = TRUE)) }
base_map <- function(p) p + geom_sf(data = land, fill = "grey96", colour = "grey70", linewidth = 0.15)
theme_map <- theme_void(base_size = 10) + theme(plot.title = element_text(size = 9.5, hjust = 0), plot.tag = element_text(face = "bold"),
                                                legend.position = "bottom", legend.key.width = unit(1.2, "cm"), legend.title = element_text(size = 8))
summ <- NULL

# --- Figure: ratio (trait-scaled / time-scaled) of each cell's share of the class's summed distinctiveness.
# One metric (summed distinctiveness; the range-weighted version was dropped, P. Roehrdanz, Oct 2026), ONE colour
# scale shared by both classes (so a pale bird map means the two trees agree, not a narrower scale), coloured on a
# log scale but labelled as a plain ratio (0.5 = half, 2 = double), symmetric about 1.
ratio_values <- function(tx, metric = "share"){
  d <- read.csv(sprintf("tables/edshare_cells_%s.csv", tx)); a <- d[[paste0(metric, "_time")]]; b <- d[[paste0(metric, "_trait")]]
  v <- log2((b / sum(b)) / (a / sum(a))); v[d$richness < min_rich | !is.finite(v)] <- NA; list(d = d, v = v, a = a, b = b) }
lim <- max(sapply(have, function(tx) as.numeric(quantile(abs(ratio_values(tx)$v), clip_q, na.rm = TRUE))))   # shared, from the wider class
ratio_breaks <- log2(c(0.5, 0.7, 1, 1.4, 2)); ratio_breaks <- ratio_breaks[abs(ratio_breaks) <= lim]
ratio_panel <- function(tx, tag, metric = "share"){
  rv <- ratio_values(tx, metric); d <- rv$d; v <- rv$v; vc <- pmax(pmin(v, lim), -lim)
  pri <- read.csv(sprintf("tables/places_priority_%s.csv", tx)); pc <- pri$cell[pri$freq_time >= 0.5 | pri$freq_trait >= 0.5]; vp <- v[match(pc, d$cell)]
  summ <<- rbind(summ, data.frame(taxon = tx, metric = metric, n_cells_mapped = sum(!is.na(v)), clip_log2 = round(lim, 2), clip_ratio = round(2^lim, 2),
                                  r_time_trait = round(cor(rv$a, rv$b, method = "spearman"), 3),
                                  pct_cells_trait_double = round(100 * mean(v > 1, na.rm = TRUE), 1), pct_cells_time_double = round(100 * mean(v < -1, na.rm = TRUE), 1),
                                  pct_cells_within_20pct = round(100 * mean(abs(v) < log2(1.2), na.rm = TRUE), 1),
                                  pct_priority_cells_ratio_gt1 = round(100 * mean(vp > 0, na.rm = TRUE), 1),
                                  median_ratio_priority = round(2^median(vp, na.rm = TRUE), 2), median_ratio_all = round(2^median(v, na.rm = TRUE), 2)))
  r <- template; r[] <- NA; r[d$cell] <- vc
  base_map(ggplot()) + geom_spatraster(data = r) +
    scale_fill_gradient2(low = PAL_DIV$low, mid = PAL_DIV$mid, high = PAL_DIV$high, limits = c(-lim, lim), na.value = NA,
                         breaks = ratio_breaks, labels = function(x) format(round(2^x, 2), drop0trailing = TRUE),
                         name = "Share of summed distinctiveness,
trait-scaled relative to time-scaled tree") +
    labs(tag = tag, title = tools::toTitleCase(tx)) + theme_map
}
# (Continent breakdown of the priority cells dropped on 2026-10-09: near-identical between trees; the
#  nearest-country helper cont_of() is kept for reuse.)
pan <- lapply(seq_along(have), function(i) ratio_panel(have[i], letters[i]))
figA <- wrap_plots(pan, ncol = 2) + plot_layout(guides = "collect") & theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.title = element_text(size = 8.5), legend.title.position = "top")
ggsave("figures/Fig_edshare_ratio.png", figA, width = 12, height = 4.6, dpi = 200)
ggsave("figures/Fig_edshare_ratio.pdf", figA, width = 12, height = 4.6)
write.csv(summ, "tables/edshare_summary.csv", row.names = FALSE); print(summ, row.names = FALSE)

# (The continuous priority-score maps, Figure B, were dropped on 2026-10-09: with 500 to 760 selected cells
#  of ~16,500 they read as a dot plot and add nothing beyond Fig. Y. prio_* columns remain in the tables.)
cat("wrote figures/Fig_edshare_ratio.*
")

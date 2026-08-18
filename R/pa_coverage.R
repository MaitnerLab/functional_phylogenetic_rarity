# Descriptive baseline for area-based surrogacy (script 11): how much diversity the CURRENT
# protected-area network already captures, at the 100 km grid scale.
#
# The surrogacy analysis itself is run FROM SCRATCH (no PA lock-in), because pre-seeding the
# ~24%-of-area PA cells saturates every FD metric and makes surrogacy unidentifiable. Instead we
# report existing protection separately, here: the fraction of species, functional diversity
# (FRic hull volume, occupied-bin richness) and phylogenetic diversity (time- and trait-scaled)
# held by the species that occur in >=1 protected cell.
#
# CAVEAT (state in the manuscript): 100 km cells OVERESTIMATE protection - a cell counts as
# protected if a coverage_threshold fraction overlaps a PA, and a species counts as protected if
# it occurs in any such cell. This is a crude upper bound, adequate for a relative baseline.

library(ape)
library(Matrix)
library(geometry)

# Faith's PD fraction: edge length of the subtree spanning `keep` tips / edge length spanning
# the full `all_tips` set (both restricted to tips present in the tree).
.pd_fraction <- function(tree, keep_tips, all_tips){
  all_tips  <- intersect(all_tips, tree$tip.label)
  keep_tips <- intersect(keep_tips, all_tips)
  if(length(keep_tips) < 2 || length(all_tips) < 2) return(NA_real_)
  pd_all  <- sum(ape::keep.tip(tree, all_tips)$edge.length)
  pd_keep <- sum(ape::keep.tip(tree, keep_tips)$edge.length)
  if(pd_all <= 0) return(NA_real_)
  pd_keep / pd_all
}

# Coverage for ONE replicate (given already-reduced traits and the two trees).
pa_coverage_one <- function(cbs, locked_cells, traits_reduced,
                            time_tree = NULL, trait_tree = NULL,
                            metrics = c("fric","occbin"), occbin_bins = 4){

  traits_reduced <- traits_reduced[cbs$species, , drop = FALSE]
  pa_present <- Matrix::colSums(cbs$matrix[locked_cells, , drop = FALSE]) > 0
  pa_idx     <- which(pa_present)

  out <- data.frame(metric = "species",
                    pa_value  = length(pa_idx),
                    max_value = cbs$n_species,
                    coverage  = length(pa_idx) / cbs$n_species)

  if("fric" %in% metrics){
    vol_all <- robust_convhulln(traits_reduced)
    vol_pa  <- robust_convhulln(traits_reduced[pa_idx, , drop = FALSE])
    out <- rbind(out, data.frame(metric = "fric", pa_value = vol_pa,
                                 max_value = vol_all,
                                 coverage = if(vol_all > 0) vol_pa / vol_all else NA_real_))
  }

  if("occbin" %in% metrics){
    d <- ncol(traits_reduced)
    box_idx <- vapply(seq_len(d), function(k){
      rng <- range(traits_reduced[, k])
      br  <- seq(rng[1], rng[2], length.out = occbin_bins + 1)
      as.integer(cut(traits_reduced[, k], breaks = br, include.lowest = TRUE, labels = FALSE))
    }, integer(cbs$n_species))
    box_id  <- as.integer(factor(apply(box_idx, 1, paste, collapse = "_")))
    n_boxes <- max(box_id)
    pa_boxes <- length(unique(box_id[pa_idx]))
    out <- rbind(out, data.frame(metric = "occbin", pa_value = pa_boxes,
                                 max_value = n_boxes, coverage = pa_boxes / n_boxes))
  }

  pa_names  <- cbs$species[pa_idx]
  all_names <- cbs$species
  if(!is.null(time_tree)){
    out <- rbind(out, data.frame(metric = "pd_time", pa_value = NA_real_, max_value = NA_real_,
                                 coverage = .pd_fraction(time_tree, pa_names, all_names)))
  }
  if(!is.null(trait_tree)){
    out <- rbind(out, data.frame(metric = "pd_trait", pa_value = NA_real_, max_value = NA_real_,
                                 coverage = .pd_fraction(trait_tree, pa_names, all_names)))
  }
  out
}

#' PA-coverage baseline averaged over replicates.
#'
#' Builds cbs once, maps the protected terra cells to locked cbs positions, then averages the
#' per-replicate coverage of species / FRic / occbin / PD(time) / PD(trait) over the first
#' `baseline_reps` replicates (coverage of species is replicate-invariant; FD/PD vary slightly
#' with the reconstructed traits/trees, so a few reps give a stable mean).
#' @return data.frame(metric, mean_coverage, sd_coverage, n_reps).
pa_coverage_baseline <- function(occurrence_folder, time_trees, trait_tree_dir, trait_dir,
                                 protected_cells,
                                 pca_axes = NULL, pca_variance = NULL,
                                 metrics = c("fric","occbin"), occbin_bins = 4,
                                 min_coverage = 0.01, baseline_reps = 10){

  source("R/build_cbs.R"); source("R/reduce_traits_pca.R")
  source("R/protected_area_cells.R"); source("R/robust_convhulln.R")

  trait_files <- list.files(trait_dir, pattern = ".rds", full.names = TRUE)
  trait_trees <- list.files(trait_tree_dir, pattern = ".tre", full.names = TRUE)
  ord <- order(readr::parse_number(basename(trait_files)))
  trait_files <- trait_files[ord]
  time_trees  <- readRDS(time_trees)

  tip_ref <- read.tree(trait_trees[1])$tip.label
  cbs <- build_cbs(occurrence_folder, tree_tips = tip_ref, min_coverage = min_coverage)
  locked <- locked_cells_from_pa(protected_cells, cbs)

  reps <- utils::head(seq_along(trait_files), baseline_reps)
  per <- lapply(reps, function(f){
    it <- readr::parse_number(basename(trait_files[f]))
    traits_i <- readRDS(trait_files[f])
    traits_i <- if(!is.null(pca_axes)) reduce_traits_pca(traits_i, n_axes = pca_axes)
                else if(!is.null(pca_variance)) reduce_traits_pca(traits_i, variance_retained = pca_variance)
                else traits_i
    tt_file <- paste(unlist(strsplit(trait_trees[f], split = "[0-9]+")), collapse = as.character(it))
    pa_coverage_one(cbs, locked, traits_i,
                    time_tree  = time_trees[[it]],
                    trait_tree = read.tree(tt_file),
                    metrics = metrics, occbin_bins = occbin_bins)
  })

  all <- do.call(rbind, per)
  agg <- do.call(rbind, lapply(split(all, all$metric), function(df){
    data.frame(metric = df$metric[1],
               mean_coverage = mean(df$coverage, na.rm = TRUE),
               sd_coverage   = stats::sd(df$coverage, na.rm = TRUE),
               n_reps = sum(!is.na(df$coverage)))
  }))
  rownames(agg) <- NULL
  agg[match(c("species","fric","occbin","pd_time","pd_trait"), agg$metric, nomatch = 0), ]
}

# Per-tree latitudinal PD/PDI slopes for the two BASELINES used in the single-trait SI figure:
# time-scaled (raw posterior tree) and trait-scaled by ALL traits (cached trait-scaled trees in
# phylogenies/output/unique_traits/). Computed identically to the single-trait dots (same build_cbs,
# same z-scoring of PD, raw PDI, 20 trees), so the reference lines and their +/- 1 SD across-tree
# bands are directly comparable to the single-trait points.
#
# RESUMABLE: one unit = (taxon, rep), producing a time-scaled and a trait-scaled slope row; the
# per-rep cache (tables/baseline_gradient_byrep.csv) is checkpointed after every rep and reused on
# restart. The summary (tables/baseline_gradient_slopes.csv) is recomputed from the full cache.
# NOTE: run this ALONE - the dense bird community matrix + n_total=32 sims OOM the 15.5 GB machine.

suppressMessages({ library(ape); library(PhyloMeasures); library(Matrix); library(dplyr); library(terra) })
source("R/build_cbs.R")

n_reps <- 20
template <- rast("spatial_data/template/template.tif")
cell_distance <- function(cells){ xy <- xyFromCell(template, cells)
  ll <- project(vect(xy, crs = crs(template)), "EPSG:4326"); abs(geom(ll)[, "y"]) * 111.32 / 1000 }

taxa <- list(
  mammals = list(trees = "phylogenies/mammal_trees.rds", occ = "spatial_data/mammals/mammal_tidy/",
                 dir = "phylogenies/output/unique_traits/mammals", base = "mammals_unique_traits"),
  birds   = list(trees = "phylogenies/bird_trees.rds",   occ = "spatial_data/birds/bird_tidy/",
                 dir = "phylogenies/output/unique_traits/birds",   base = "birds_unique_traits"))

byrep_file  <- "tables/baseline_gradient_byrep.csv"
tmp_file    <- paste0(byrep_file, ".tmp")
summary_file <- "tables/baseline_gradient_slopes.csv"
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(byrep_file)) file.remove(byrep_file); file.rename(tmp_file, byrep_file) }

cache <- if(file.exists(byrep_file)) read.csv(byrep_file, stringsAsFactors = FALSE) else NULL
done  <- if(is.null(cache)) character(0) else unique(paste(cache$taxon, cache$rep, sep = "|"))

for(tx in names(taxa)){
  cfg <- taxa[[tx]]
  if(all(paste(tx, seq_len(n_reps), sep = "|") %in% done)){ message(tx, ": all cached, skipping"); next }
  time_all <- readRDS(cfg$trees)
  cbs  <- build_cbs(cfg$occ, tree_tips = time_all[[1]]$tip.label, min_coverage = 0.01)
  comm <- as.matrix(cbs$matrix); storage.mode(comm) <- "integer"
  dist <- cell_distance(cbs$cells)
  slope_of <- function(tree){
    tr <- keep.tip(tree, intersect(tree$tip.label, cbs$species))
    cc <- comm[, tr$tip.label, drop = FALSE]
    pd_z <- as.numeric(scale(PhyloMeasures::pd.query(tr, cc, standardize = FALSE)))
    pdi  <- PhyloMeasures::pd.query(tr, cc, standardize = TRUE)
    c(PD = unname(coef(lm(pd_z ~ dist))[2]), PDI = unname(coef(lm(pdi ~ dist))[2]))
  }
  for(i in seq_len(n_reps)){
    if(paste(tx, i, sep = "|") %in% done) next
    st <- slope_of(time_all[[i]])
    ta <- slope_of(read.tree(file.path(cfg$dir, paste0(cfg$base, i, ".tre"))))
    cache <- rbind(cache,
      data.frame(taxon = tx, ref = "Time-scaled",               rep = i, PD = st["PD"], PDI = st["PDI"]),
      data.frame(taxon = tx, ref = "Trait-scaled (all traits)", rep = i, PD = ta["PD"], PDI = ta["PDI"]))
    done <- c(done, paste(tx, i, sep = "|")); checkpoint(cache)
    message(tx, " rep ", i, " done")
  }
}
summ <- cache %>% group_by(taxon, ref) %>%
  summarise(PD_mean = mean(PD), PD_sd = sd(PD), PDI_mean = mean(PDI), PDI_sd = sd(PDI), .groups = "drop")
write.csv(summ, summary_file, row.names = FALSE)
print(as.data.frame(summ), row.names = FALSE, digits = 3)
cat("wrote", summary_file, "\n")

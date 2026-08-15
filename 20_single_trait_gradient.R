# Stage 2 (SI): sensitivity of the latitudinal PD/PDI gradient to WHICH single trait rescales the
# tree. For each taxon and each individual trait, rescale each of n_reps posterior time trees by that
# one trait (traittree), compute trait-scaled PD/PDI per 100 km cell (PhyloMeasures), and regress on
# distance from the equator SEPARATELY FOR EACH TREE. This yields n_reps slopes per trait, so we can
# report a mean and an error bar (spread across posterior trees = phylogenetic uncertainty). The
# time-scaled baseline and the all-traits (unique) slopes come from tables/latitude_gradient_slopes.csv.
#
# RESUMABLE: one job = one (taxon, trait, rep); completed jobs are cached per row to
# tables/single_trait_gradient_byrep.csv and skipped on restart. The per-trait summary
# (tables/single_trait_gradient_slopes.csv) is recomputed from the full cache.

suppressMessages({ library(ape); library(traittree); library(PhyloMeasures); library(Matrix)
                   library(dplyr); library(terra) })
source("R/build_cbs.R")

n_reps <- 20
template <- rast("spatial_data/template/template.tif")
cell_distance <- function(cells){ xy <- xyFromCell(template, cells)
  ll <- project(vect(xy, crs = crs(template)), "EPSG:4326"); abs(geom(ll)[, "y"]) * 111.32 / 1000 }

taxa <- list(
  mammals = list(trees = "phylogenies/mammal_trees.rds", occ = "spatial_data/mammals/mammal_tidy/",
                 traits = "trait_data/unique_traits/mammals.rds"),
  birds   = list(trees = "phylogenies/bird_trees.rds",   occ = "spatial_data/birds/bird_tidy/",
                 traits = "trait_data/unique_traits/birds.rds"))

byrep_file  <- "tables/single_trait_gradient_byrep.csv"
summary_file <- "tables/single_trait_gradient_slopes.csv"

# --- resume: load any per-rep cache and record done (taxon|trait|rep) keys ---
cache <- if(file.exists(byrep_file)) read.csv(byrep_file, stringsAsFactors = FALSE) else NULL
done  <- if(is.null(cache)) character(0) else with(cache, paste(taxon, trait, rep, sep = "|"))
checkpoint <- function(d){ tmp <- paste0(byrep_file, ".tmp"); write.csv(d, tmp, row.names = FALSE)
  if(file.exists(byrep_file)) file.remove(byrep_file); file.rename(tmp, byrep_file) }

for(tx in names(taxa)){
  cfg <- taxa[[tx]]
  time_all <- readRDS(cfg$trees)
  traits <- readRDS(cfg$traits); names(traits)[1] <- "species"
  traits$species <- gsub(" ", "_", traits$species)
  trait_cols <- setdiff(names(traits), "species")
  traits[trait_cols] <- lapply(traits[trait_cols], function(x) log10(x))   # all traits log10 (as in script 4)

  # skip loading cbs (slow) if every job for this taxon is already cached
  taxon_keys <- as.vector(outer(trait_cols, seq_len(n_reps), function(a, b) paste(tx, a, b, sep = "|")))
  if(all(taxon_keys %in% done)){ message(tx, ": all cached, skipping"); next }

  cbs  <- build_cbs(cfg$occ, tree_tips = time_all[[1]]$tip.label, min_coverage = 0.01)
  comm <- as.matrix(cbs$matrix); storage.mode(comm) <- "integer"
  dist <- cell_distance(cbs$cells)

  for(tr in trait_cols){
    for(i in seq_len(n_reps)){
      key <- paste(tx, tr, i, sep = "|")
      if(key %in% done) next
      message(tx, " / ", tr, " / rep ", i)
      tree <- time_all[[i]]
      df <- data.frame(species = tree$tip.label) %>% left_join(traits[, c("species", tr)], by = "species")
      df[[tr]] <- as.numeric(scale(df[[tr]]))
      st <- tryCatch(traittree::scale_branches_multidimensional(tree = tree, traits = df),
                     error = function(e){ message("  scale error rep ", i, ": ", conditionMessage(e)); NULL })
      if(is.null(st)) next
      st <- keep.tip(st, cbs$species)
      cc <- comm[, st$tip.label, drop = FALSE]
      pd_z  <- as.numeric(scale(PhyloMeasures::pd.query(st, cc, standardize = FALSE)))
      pdi   <- PhyloMeasures::pd.query(st, cc, standardize = TRUE)
      row <- data.frame(taxon = tx, trait = tr, rep = i,
                        PD_slope  = unname(coef(lm(pd_z ~ dist))[2]),
                        PDI_slope = unname(coef(lm(pdi  ~ dist))[2]))
      cache <- rbind(cache, row); done <- c(done, key); checkpoint(cache)
    }
  }
}

# --- per-trait summary: mean, sd, se across posterior trees ---
se <- function(x) sd(x) / sqrt(length(x))
summ <- cache %>% group_by(taxon, trait) %>%
  summarise(n_reps = dplyr::n(),                                  # sd/se first: mean-assign shadows the col
            PD_sd = sd(PD_slope),   PD_se = se(PD_slope),   PD_slope = mean(PD_slope),
            PDI_sd = sd(PDI_slope), PDI_se = se(PDI_slope), PDI_slope = mean(PDI_slope),
            .groups = "drop")
write.csv(summ, summary_file, row.names = FALSE)
cat("wrote", byrep_file, "(", nrow(cache), "rows) and", summary_file, "(", nrow(summ), "traits)\n")

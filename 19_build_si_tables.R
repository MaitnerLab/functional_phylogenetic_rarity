# Build all Supplementary Tables (S1-S11) from committed result CSVs. Writes one tidy, presentation-
# ready CSV per table to tables/si_tables/ . Every input traces to a committed analysis script:
#   S1 <- 10 ; S2,S5 <- 11 ; S4 <- 12 ; S3 <- 13 ; S6,S7 <- 16 ; S10 <- 17 ;
#   S8 <- three-way sim (18c/18d adapt, Fig 2 companion) ; S9 <- three-way model sim (18f, Fig S1 companion) ;
#   S11 <- 14 (latitudinal-gradient slopes).
# Re-running this script reproduces every table; missing inputs are skipped with a warning.

options(stringsAsFactors = FALSE)
dir.create("tables/si_tables", showWarnings = FALSE, recursive = TRUE)
rd <- function(f) if(file.exists(f)) read.csv(f) else { warning("missing: ", f); NULL }
wr <- function(df, n) if(!is.null(df)) write.csv(df, file.path("tables/si_tables", n), row.names = FALSE)
rnd <- function(x, d = 3) round(as.numeric(x), d)
pctc <- function(x) paste0(round(as.numeric(x)), "%")

# S1 species-level surrogacy (FRic)
d <- rd("tables/species_level_surrogacy_summary.csv")
if(!is.null(d)) wr(with(d[order(d$taxon, d$trait_set), ], data.frame(
  Taxon = taxon, `Trait set` = trait_set, `Surrogacy time` = rnd(mean_surrogacy_time),
  `Surrogacy trait` = rnd(mean_surrogacy_trait), `Trait gt time pct` = pctc(pct_trait_better_than_time),
  check.names = FALSE)), "Table_S1_species_surrogacy.csv")

# S2 area-level surrogacy (FRic + occbin)
d <- rd("tables/area_level_surrogacy_summary.csv")
if(!is.null(d)) wr(with(d[order(d$taxon, d$trait_set, d$metric), ], data.frame(
  Taxon = taxon, `Trait set` = trait_set, Metric = metric, `Surrogacy time` = rnd(mean_surrogacy_time),
  `Surrogacy trait` = rnd(mean_surrogacy_trait), `Trait gt time pct` = pctc(pct_trait_better_than_time),
  check.names = FALSE)), "Table_S2_area_surrogacy.csv")

# S3 dendrogram-FD surrogacy + richness baseline
d <- rd("tables/area_dendro_fd_surrogacy_summary.csv")
if(!is.null(d)) wr(with(d[order(d$taxon, d$trait_set), ], data.frame(
  Taxon = taxon, `Trait set` = trait_set, `Surrogacy time` = rnd(mean_surrogacy_time),
  `Surrogacy trait` = rnd(mean_surrogacy_trait), `Surrogacy richness` = rnd(mean_surrogacy_richness),
  `Trait gt time pct` = pctc(pct_trait_better_than_time),
  `Trait gt richness pct` = pctc(pct_trait_better_than_richness), check.names = FALSE)),
  "Table_S3_dendro_fd_surrogacy.csv")

# S4 endemism surrogacy (hotspot + representation) + richness
d <- rd("tables/area_endemism_surrogacy_summary.csv")
if(!is.null(d)) wr(with(d[order(d$taxon, d$trait_set, d$framing), ], data.frame(
  Taxon = taxon, `Trait set` = trait_set, Framing = framing, Time = rnd(mean_time),
  Trait = rnd(mean_trait), Richness = rnd(mean_richness), `Trait gt time pct` = pctc(pct_trait_gt_time),
  `Trait gt richness pct` = pctc(pct_trait_gt_richness), check.names = FALSE)),
  "Table_S4_endemism_surrogacy.csv")

# S5 protected-area coverage baseline
d <- rd("tables/area_pa_coverage_baseline.csv")
if(!is.null(d)){
  lab <- c(species = "Species", fric = "FRic", occbin = "Occbin", pd_time = "PD (time)", pd_trait = "PD (trait)")
  d$metric <- factor(d$metric, levels = names(lab))
  d <- d[order(d$taxon, d$trait_set, d$metric), ]
  wr(data.frame(Taxon = d$taxon, `Trait set` = d$trait_set, Metric = lab[as.character(d$metric)],
                `Mean coverage` = rnd(d$mean_coverage), check.names = FALSE), "Table_S5_pa_coverage.csv")
}

# S6 occupied-bin richness sensitivity
d <- rd("tables/occbin_bin_sensitivity.csv")
if(!is.null(d)) wr(data.frame(`Bins per axis` = d$bins_per_axis, `Total bins` = d$total_bins,
  `Surrogacy time` = rnd(d$surrogacy_time), `Surrogacy trait` = rnd(d$surrogacy_trait),
  check.names = FALSE), "Table_S6_occbin_sensitivity.csv")

# S7 dendrogram linkage robustness
d <- rd("tables/dendro_linkage_robustness.csv")
if(!is.null(d)) wr(data.frame(Linkage = d$linkage, `Surrogacy time` = rnd(d$surrogacy_time),
  `Surrogacy trait` = rnd(d$surrogacy_trait), `Surrogacy richness` = rnd(d$surrogacy_richness),
  check.names = FALSE), "Table_S7_dendro_linkage.csv")

# Surrogacy of each tool in the three-way sim, matching Fig 2 / Fig S1: fraction of the full-space
# accumulation captured relative to random (0) and the full-trait greedy ceiling (1), clipped to [-1,2].
.three_way_surrogacy <- function(d){
  clip <- function(x, lo = -1, hi = 2) pmin(pmax(x, lo), hi)
  den  <- d$auc_ceil - d$auc_random
  d <- d[is.finite(den) & den > 0, ]; den <- d$auc_ceil - d$auc_random
  d$s_time  <- clip((d$auc_time  - d$auc_random) / den)
  d$s_trait <- clip((d$auc_trait - d$auc_random) / den)
  d$s_fd    <- clip((d$auc_fd    - d$auc_random) / den)
  best <- max.col(as.matrix(d[, c("s_time","s_trait","s_fd")]), ties.method = "first")  # 1 time, 2 trait, 3 fd
  d$trait_best <- best == 2; d$fd_best <- best == 3; d$trait_gt_time <- d$s_trait > d$s_time
  d$metric <- factor(c(fric = "FRic", occbin = "Occupied bins", fd_dendro = "Dendrogram FD")[d$metric],
                     levels = c("FRic","Occupied bins","Dendrogram FD"))
  d
}

# S8 three-way simulation surrogacy vs rate heterogeneity (Fig 2 companion; Brownian trait model, adaptive sample)
d <- rd("tables/sim_three_way_random_adapt.csv")
if(!is.null(d)){
  d <- .three_way_surrogacy(d)
  labb <- c("< 0.25 (near-clock)", "0.25 to 1", "1 to 3", "> 3")
  d$bin <- factor(labb[findInterval(d$rate_cv, c(0.25, 1, 3)) + 1], levels = labb)
  a <- aggregate(cbind(s_time, s_trait, s_fd, trait_best, fd_best, trait_gt_time) ~ metric + bin, data = d, FUN = mean)
  n <- aggregate(s_time ~ metric + bin, data = d, FUN = length); names(n)[3] <- "n"
  a <- merge(a, n, by = c("metric","bin")); a <- a[order(a$metric, a$bin), ]
  wr(data.frame(Metric = a$metric, `Rate CV` = as.character(a$bin), n = a$n,
    `Surrogacy time` = rnd(a$s_time), `Surrogacy trait` = rnd(a$s_trait), `Surrogacy direct FD` = rnd(a$s_fd),
    `Trait best pct` = pctc(100 * a$trait_best), `Direct FD best pct` = pctc(100 * a$fd_best),
    `Trait gt time pct` = pctc(100 * a$trait_gt_time), check.names = FALSE), "Table_S8_sim_surrogacy_by_rate.csv")
}
if(file.exists("tables/si_tables/Table_S8_incomplete_traits_sim.csv"))
  file.remove("tables/si_tables/Table_S8_incomplete_traits_sim.csv")   # superseded by the new three-way sim

# S9 three-way simulation under alternative trait-evolution models (Fig S1 companion; pooled over the sampled plane)
d <- rd("tables/sim_three_way_models_raw.csv")
if(!is.null(d)){
  d <- .three_way_surrogacy(d)
  d$model <- factor(d$model, levels = c("Brownian motion","Ornstein-Uhlenbeck","Early burst","Two-rate","Rate-as-a-trait BM"))
  a <- aggregate(cbind(s_time, s_trait, s_fd, trait_best, fd_best) ~ model + metric, data = d, FUN = mean)
  a <- a[order(a$model, a$metric), ]
  wr(data.frame(Model = a$model, Metric = a$metric,
    `Surrogacy time` = rnd(a$s_time), `Surrogacy trait` = rnd(a$s_trait), `Surrogacy direct FD` = rnd(a$s_fd),
    `Trait best pct` = pctc(100 * a$trait_best), `Direct FD best pct` = pctc(100 * a$fd_best),
    check.names = FALSE), "Table_S9_altmodel_sim.csv")
}

# S10 molecular benchmark
d <- rd("tables/molecular_benchmark_summary.csv")
if(!is.null(d)) wr(data.frame(`Trait set` = d$trait_set, `Species subset` = d$subset,
  `ED time` = rnd(d$ed_time, 2), `ED molecular` = rnd(d$ed_molecular, 2), `ED trait` = rnd(d$ed_trait, 2),
  check.names = FALSE), "Table_S10_molecular_benchmark.csv")

# S11 latitudinal-gradient slopes (PD and PDI vs distance from equator), time vs trait, both trait sets
d <- rd("tables/latitude_gradient_slopes.csv")
if(!is.null(d)){
  d <- d[order(d$taxon, d$trait_set), ]
  wr(data.frame(Taxon = d$taxon, `Trait set` = d$trait_set,
    `PD slope time` = rnd(d$PD_time), `PD slope trait` = rnd(d$PD_trait),
    `PDI slope time` = rnd(d$PDI_time), `PDI slope trait` = rnd(d$PDI_trait),
    check.names = FALSE), "Table_S11_latitude_slopes.csv")
}

cat("Wrote:", paste(list.files("tables/si_tables"), collapse = ", "), "\n")

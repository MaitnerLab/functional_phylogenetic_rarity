# Build all Supplementary Tables (S1-S10) from committed result CSVs. Writes one tidy, presentation-
# ready CSV per table to tables/si_tables/ . Every input traces to a committed analysis script:
#   S1 <- 11 ; S2,S5 <- 12 ; S4 <- 13 ; S3 <- 14 ; S8 <- 15 ; S6,S7 <- 16 ; S10 <- 17 ; S9 <- Fig 2 sim.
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

# S8 incomplete-traits sim (full-space eval, mean over n_measured)
d <- rd("tables/sim_incomplete_traits_summary.csv")
if(!is.null(d)){
  d <- d[d$eval == "full", ]
  a <- aggregate(cbind(time, trait, pct_trait_win) ~ metric + sigma, data = d, FUN = mean)
  a <- a[order(a$metric, a$sigma), ]
  wr(data.frame(Metric = a$metric, Sigma = a$sigma, `Surrogacy time` = rnd(a$time),
    `Surrogacy trait` = rnd(a$trait), `Trait gt time pct` = pctc(a$pct_trait_win), check.names = FALSE),
    "Table_S8_incomplete_traits_sim.csv")
}

# S9 alternative-model sim (ED, full trait coverage, mean over rate params)
d <- rd("tables/model_comparison_summary.csv")
if(!is.null(d)){
  d <- d[d$metric == "ED" & d$target %in% c("fd_all", "fu_all"), ]
  d$nt <- as.numeric(d$n_traits_measured)
  d <- do.call(rbind, lapply(split(d, d$model), function(g) g[g$nt == max(g$nt), ]))
  a <- aggregate(cor ~ model + target + scale, data = d, FUN = mean)
  gv <- function(m, tg, sc){ v <- a$cor[a$model == m & a$target == tg & a$scale == sc]; if(length(v)) rnd(v[1]) else NA }
  labm <- c(BMvar = "BM (variable rate)", OU = "OU", EB = "Early burst", lognormal = "Lognormal", Brownie = "Brownie (two-rate)")
  ms <- intersect(c("BMvar","OU","EB","lognormal","Brownie"), unique(a$model))
  wr(data.frame(Model = labm[ms],
    `fd time` = sapply(ms, gv, "fd_all", "time-scaled"), `fd trait` = sapply(ms, gv, "fd_all", "trait-scaled"),
    `fu time` = sapply(ms, gv, "fu_all", "time-scaled"), `fu trait` = sapply(ms, gv, "fu_all", "trait-scaled"),
    check.names = FALSE, row.names = NULL), "Table_S9_altmodel_sim.csv")
}

# S10 molecular benchmark
d <- rd("tables/molecular_benchmark_summary.csv")
if(!is.null(d)) wr(data.frame(`Trait set` = d$trait_set, `Species subset` = d$subset,
  `ED time` = rnd(d$ed_time, 2), `ED molecular` = rnd(d$ed_molecular, 2), `ED trait` = rnd(d$ed_trait, 2),
  check.names = FALSE), "Table_S10_molecular_benchmark.csv")

cat("Wrote:", paste(list.files("tables/si_tables"), collapse = ", "), "\n")

# Figure: area-level accumulation curves with a species-richness baseline (main-text Fig 6 / Fig S1).
# For one replicate, selects 100 km grid cells by random / max-PD(time) / max-PD(trait) / max-richness
# / max-metric(ceiling), and plots the fraction of a functional metric captured vs fraction of area,
# for an EXTENT metric (occupied-bin richness; trait-scaling wins) and a REPRESENTATION metric
# (dendrogram FD; the richness baseline coincides with time-scaling, exposing the confound).
# Writes the curve data to tables/fig_area_curves_data.csv and the figure to figures/.

library(ape); library(Matrix); library(geometry); library(ggplot2); library(dplyr)
source("R/palette.R")
source("R/build_cbs.R"); source("R/reduce_traits_pca.R"); source("R/greedy_area_pd.R")
source("R/greedy_area_coverage.R"); source("R/area_fd_metrics.R"); source("R/get_aucs.R")
source("R/spatial_endemism.R"); source("R/endemism_surrogacy.R")

build_area_curves <- function(taxon = "mammals", trait_set = "unique", pca_axes = 4, occbin_bins = 4,
                              max_area_frac = 0.5, rep_idx = 1){
  occ  <- sprintf("spatial_data/%s/%s_tidy/", taxon, sub("s$","",taxon))
  ttree_dir <- sprintf("phylogenies/output/%s_traits/%s/", trait_set, taxon)
  tdir      <- sprintf("trait_data/output/%s_traits/%s/", trait_set, taxon)
  time_rds  <- sprintf("phylogenies/%s_trees.rds", sub("s$","",taxon))

  trait_trees <- sort(list.files(ttree_dir, pattern = ".tre", full.names = TRUE))
  trait_files <- sort(list.files(tdir, pattern = ".rds", full.names = TRUE))
  it <- readr::parse_number(basename(trait_files[rep_idx]))
  trait_tree <- read.tree(trait_trees[rep_idx]); time_tree <- readRDS(time_rds)[[it]]
  traits <- if(!is.null(pca_axes)) reduce_traits_pca(readRDS(trait_files[rep_idx]), n_axes = pca_axes) else readRDS(trait_files[rep_idx])
  cbs <- build_cbs(occ, tree_tips = trait_tree$tip.label, min_coverage = 0.01)
  traits <- traits[cbs$species, , drop = FALSE]
  n_cells <- cbs$n_cells; cell_sp <- cbs_cell_species(cbs)

  # structures
  ctx   <- make_metric_context(traits, metrics = c("occbin"), occbin_bins = occbin_bins)
  fdend <- functional_dendrogram(traits)
  fd_ctx <- tree_branch_context(fdend, cbs, weight_by_range = FALSE)
  star <- ape::stree(cbs$n_species, "star"); star$tip.label <- cbs$species; star$edge.length <- rep(1, nrow(star$edge))

  # cell orders
  set.seed(1)
  ord <- list(
    Random               = sample(n_cells, floor(max_area_frac * n_cells)),
    `Max PD (time)`      = greedy_area_pd(time_tree,  cbs, max_area_frac = max_area_frac)$order,
    `Max PD (trait)`     = greedy_area_pd(trait_tree, cbs, max_area_frac = max_area_frac)$order,
    `Max richness`       = greedy_area_pd(star,       cbs, max_area_frac = max_area_frac)$order,
    occbin_ceiling       = greedy_area_coverage(metric_incidence("occbin", cbs, ctx), max_area_frac = max_area_frac)$order,
    fd_ceiling           = greedy_area_pd(fdend,      cbs, max_area_frac = max_area_frac)$order)

  pct <- 10^seq(log10(0.0002), log10(max_area_frac), length.out = 40)

  occ_curve <- function(order){
    n_at <- pmin(pmax(round(pct * n_cells), 1L), length(order))
    covered <- logical(cbs$n_species); occ <- logical(ctx$n_boxes); tot <- 0L; bp <- 1L; cap <- rep(NA_real_, length(pct))
    for(s in seq_along(order)){
      new <- cell_sp[[order[s]]][!covered[cell_sp[[order[s]]]]]
      if(length(new)){ covered[new] <- TRUE; b <- unique(ctx$box_id[new]); nb <- b[!occ[b]]; occ[nb] <- TRUE; tot <- tot + length(nb) }
      while(bp <= length(n_at) && s == n_at[bp]){ cap[bp] <- tot; bp <- bp + 1L }
      if(bp > length(n_at)) break
    }
    data.frame(area_frac = n_at / n_cells, captured = cap / ctx$n_boxes)
  }
  fd_curve <- function(order){ c <- endemism_captured_curve(order, fd_ctx, pct, n_cells); data.frame(area_frac = c$area_frac, captured = c$captured_frac) }

  ord_lab <- c("Random","Max PD (time)","Max PD (trait)","Max richness","Ceiling")
  mk <- function(keys, curvef, panel){
    do.call(rbind, lapply(names(keys), function(k){ d <- curvef(ord[[k]]); d$Order <- keys[[k]]; d$Metric <- panel; d }))
  }
  A <- mk(list(Random="Random",`Max PD (time)`="Max PD (time)",`Max PD (trait)`="Max PD (trait)",
               `Max richness`="Max richness", occbin_ceiling="Ceiling"), occ_curve, "Occupied-bin richness (extent)")
  B <- mk(list(Random="Random",`Max PD (time)`="Max PD (time)",`Max PD (trait)`="Max PD (trait)",
               `Max richness`="Max richness", fd_ceiling="Ceiling"), fd_curve, "Dendrogram FD (representation)")
  dat <- rbind(A, B)
  dat$Order  <- factor(dat$Order, levels = ord_lab)
  dat$Metric <- factor(dat$Metric, levels = c("Occupied-bin richness (extent)","Dendrogram FD (representation)"))
  dat$taxon <- taxon; dat$trait_set <- trait_set
  dat
}

dat <- build_area_curves("mammals", "unique")
write.csv(dat, "tables/fig_area_curves_data.csv", row.names = FALSE)

cols <- c(pal_named("Max PD (time)", "Max PD (trait)", fd_lab = NULL,
                    richness_lab = "Max richness", random_lab = "Random"),
          "Ceiling" = "black")
ltys <- c("Random"="dashed","Max PD (time)"="solid","Max PD (trait)"="solid",
          "Max richness"="solid","Ceiling"="dotted")
p <- ggplot(dat, aes(area_frac, captured, colour = Order, linetype = Order)) +
  geom_line(linewidth = 0.8) +
  facet_wrap(~Metric) +
  scale_x_log10(labels = scales::percent) +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_manual(values = cols) + scale_linetype_manual(values = ltys) +
  labs(x = "Fraction of area protected (log scale)", y = "Functional diversity captured",
       colour = NULL, linetype = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom",
        strip.background = element_rect(fill = "grey95"), panel.grid.minor = element_blank())
ggsave("figures/Fig6_area_curves.png", p, width = 9, height = 4.2, dpi = 300)
ggsave("figures/Fig6_area_curves.pdf", p, width = 9, height = 4.2)
cat("wrote figures/Fig6_area_curves.png/.pdf and tables/fig_area_curves_data.csv\n")

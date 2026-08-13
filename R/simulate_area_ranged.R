# Area-level simulation with simulated species RANGES, to test (a) whether the area-level
# representation result (time beats trait for dendrogram-FD / endemism) survives when evaluated
# against the TRUE full trait space rather than measured traits only, and (b) whether that result
# is really driven by time-scaling or simply by SPECIES RICHNESS (time-scaled PD is strongly
# richness-correlated; representation metrics are terminal-branch = richness-like). A max-RICHNESS
# cell ordering is included as an explicit baseline: if richness captures the representation
# metrics as well as max-PD(time) does, the "time wins" is really "richness wins".
#
# Generative model: pure-birth tree rescaled to n_years; rate heterogeneity (sigma) as a rate-as-a-
# trait BM; n_total BM traits on the rate-scaled tree; trait tree scaled from the first n_measured.
# Ranges: each species occupies a right-skewed number of random cells (lognormal occupancy), so the
# assemblage / co-occurrence structure that drives the area-level effect is present.

library(phytools); library(ape); library(traittree); library(Matrix); library(geometry)
source("R/reduce_traits_pca.R"); source("R/robust_convhulln.R"); source("R/build_cbs.R")
source("R/greedy_area_pd.R"); source("R/greedy_area_coverage.R"); source("R/greedy_fric_ceiling.R")
source("R/area_fd_metrics.R"); source("R/get_aucs.R")
source("R/spatial_endemism.R"); source("R/endemism_surrogacy.R")

#' Assign species ranges on a grid under one of three models.
#'   random          - k random cells (no spatial structure).
#'   contiguous      - a contiguous blob: the k cells nearest a random grid centre (Euclidean).
#'   phylo_contiguous- contiguous blobs whose CENTRES follow a 2-D Brownian motion on the tree, so
#'                     related species have nearby, overlapping ranges (phylogenetic niche conservatism).
#' @return list(i, j) sparse row (cell) / column (species) indices.
.assign_ranges <- function(tree, n_cells, k, range_model = "random"){
  n_tips <- length(tree$tip.label)
  side   <- round(sqrt(n_cells))
  gx <- ((seq_len(n_cells) - 1) %% side); gy <- ((seq_len(n_cells) - 1) %/% side)  # cell grid coords
  if(range_model == "random"){
    i <- unlist(lapply(seq_len(n_tips), function(s) sample.int(n_cells, k[s])))
    return(list(i = i, j = rep(seq_len(n_tips), k)))
  }
  # centres: random (contiguous) or BM on the tree mapped to the grid (phylo_contiguous)
  if(range_model == "phylo_contiguous"){
    cx <- ape::rTraitCont(tree, model = "BM", sigma = 1); cy <- ape::rTraitCont(tree, model = "BM", sigma = 1)
    rescale <- function(z) (z - min(z)) / (max(z) - min(z) + 1e-9)
    ctr_x <- rescale(cx[tree$tip.label]) * (side - 1); ctr_y <- rescale(cy[tree$tip.label]) * (side - 1)
  } else {
    ctr_x <- runif(n_tips, 0, side - 1); ctr_y <- runif(n_tips, 0, side - 1)
  }
  ii <- integer(0); jj <- integer(0)
  for(s in seq_len(n_tips)){
    d2 <- (gx - ctr_x[s])^2 + (gy - ctr_y[s])^2
    cells <- order(d2)[seq_len(k[s])]                 # k nearest cells = contiguous blob
    ii <- c(ii, cells); jj <- c(jj, rep(s, k[s]))
  }
  list(i = ii, j = jj)
}

#' One replicate: tree + rate-heterogeneous traits (measured subset) + simulated ranges -> cbs.
simulate_area_ranged_one <- function(n_tips = 300, n_total = 8, n_measured = 4, sigma = 0.05,
                                     n_cells = 400, occ_meanlog = NULL, occ_sdlog = 1,
                                     range_model = "random", n_years = 1000, seed = NULL){
  if(!is.null(seed)) set.seed(seed)
  tree <- phytools::pbtree(n = n_tips)
  tree$edge.length <- tree$edge.length * (n_years / mean(diag(ape::vcv.phylo(tree))))
  node_rates <- ape::rTraitCont(tree, model = "BM", sigma = sigma, root.value = 0.1, ancestor = TRUE)
  br <- (node_rates[tree$edge[, 1]] + node_rates[tree$edge[, 2]]) / 2
  tree_rs <- tree; tree_rs$edge.length <- br^2 * tree$edge.length
  traits <- vapply(seq_len(n_total), function(j) ape::rTraitCont(tree_rs, model = "BM", sigma = 1), numeric(n_tips))
  rownames(traits) <- tree$tip.label; colnames(traits) <- paste0("t", seq_len(n_total))
  measured <- traits[, seq_len(n_measured), drop = FALSE]
  trait_tree <- traittree::scale_branches_multidimensional(
    tree = tree, traits = data.frame(species = rownames(measured), measured, check.names = FALSE))

  # ranges: right-skewed occupancy (lognormal range size) placed by the chosen spatial model
  if(is.null(occ_meanlog)) occ_meanlog <- log(0.05 * n_cells)   # median ~5% of cells
  k <- pmax(1L, pmin(n_cells, round(exp(rnorm(n_tips, occ_meanlog, occ_sdlog)))))
  ij <- .assign_ranges(tree, n_cells, k, range_model = range_model)
  m <- Matrix::sparseMatrix(i = ij$i, j = ij$j, x = 1, dims = c(n_cells, n_tips),
                            dimnames = list(as.character(seq_len(n_cells)), tree$tip.label))
  keep <- Matrix::rowSums(m) > 0                                # drop empty cells
  m <- m[keep, , drop = FALSE]
  cbs <- list(matrix = m, species = tree$tip.label, cells = which(keep),
              n_cells = nrow(m), n_species = ncol(m))
  list(time_tree = tree, trait_tree = trait_tree, traits_full = traits,
       traits_measured = measured, cbs = cbs)
}

#' Surrogacy of fric/occbin/fd_dendro/richness for one eval trait set, given fixed cell orders
#' (random, max-PD-time, max-PD-trait, max-richness). Returns one row per metric.
.eval_area_surrogacy <- function(cbs, orders, eval_traits, pca_axes = 4, occbin_bins = 4,
                                 pct_iter = c(0.0025,0.005,0.01,0.02,0.05,0.1,0.2,0.35,0.5),
                                 max_area_frac = 0.5){
  species <- cbs$species
  et <- if(!is.null(pca_axes) && ncol(eval_traits) > pca_axes) reduce_traits_pca(eval_traits, n_axes = pca_axes) else eval_traits
  et <- et[species, , drop = FALSE]

  ctx <- make_metric_context(et, metrics = c("fric","occbin"), occbin_bins = occbin_bins)
  ord <- c(orders, list(
    max_fric   = greedy_fric_ceiling(et, cbs, max_area_frac = max_area_frac)$order,
    max_occbin = greedy_area_coverage(metric_incidence("occbin", cbs, ctx), max_area_frac = max_area_frac)$order))
  curves <- lapply(ord, function(o) area_metrics_curve(o, cbs, et, ctx, pct_iter))

  fdend  <- functional_dendrogram(et)
  fd_ctx <- tree_branch_context(fdend, cbs, weight_by_range = FALSE)
  ord_fd <- greedy_area_pd(fdend, cbs, max_area_frac = max_area_frac)$order
  fd_auc <- sapply(c(orders, list(max_fd = ord_fd)), function(o){
    crv <- endemism_captured_curve(o, fd_ctx, pct_iter, cbs$n_cells); .trapz_auc(crv$area_frac, crv$captured_frac) })

  # richness captured (distinct species) along each order + max-richness ceiling
  rich_curve <- function(o){
    n_at <- pmin(pmax(round(pct_iter * cbs$n_cells), 1L), length(o))
    covered <- logical(cbs$n_species); cs <- integer(length(o))
    cell_sp <- cbs_cell_species(cbs)
    tot <- 0L
    for(s in seq_along(o)){ new <- cell_sp[[o[s]]][!covered[cell_sp[[o[s]]]]]; covered[new] <- TRUE; tot <- tot + length(new); cs[s] <- tot }
    .trapz_auc(n_at / cbs$n_cells, cs[n_at] / cbs$n_species)
  }
  rich_auc <- sapply(c(orders, list(max_richness = orders$max_richness)), rich_curve)

  s3 <- function(a, ceil){
    d <- a[[ceil]] - a[["random"]]
    c(time = (a[["max_pd_time"]] - a[["random"]]) / d, trait = (a[["max_pd_trait"]] - a[["random"]]) / d,
      richness = (a[["max_richness"]] - a[["random"]]) / d)
  }
  a_fric <- as.list(vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv$fric),   numeric(1)))
  a_occ  <- as.list(vapply(curves, function(cv) .trapz_auc(cv$area_frac, cv$occbin), numeric(1)))
  rbind(
    data.frame(metric = "fric",      t(s3(a_fric,   "max_fric"))),
    data.frame(metric = "occbin",    t(s3(a_occ,    "max_occbin"))),
    data.frame(metric = "fd_dendro", t(s3(as.list(fd_auc),   "max_fd"))),
    data.frame(metric = "richness",  t(s3(as.list(rich_auc), "max_richness")))
  )
}

#' One replicate evaluated on BOTH measured-only and the full trait space (area level).
area_ranged_surrogacy_one <- function(n_tips = 300, n_total = 8, n_measured = 4, sigma = 0.05,
                                      n_cells = 400, range_model = "random", pca_axes = 4, occbin_bins = 4,
                                      max_area_frac = 0.5, seed = NULL){
  sim <- simulate_area_ranged_one(n_tips, n_total, n_measured, sigma, n_cells = n_cells,
                                  range_model = range_model, seed = seed)
  cbs <- sim$cbs
  orders <- list(random       = sample(cbs$n_cells, floor(max_area_frac * cbs$n_cells)),
                 max_pd_time   = greedy_area_pd(sim$time_tree,  cbs, max_area_frac = max_area_frac)$order,
                 max_pd_trait  = greedy_area_pd(sim$trait_tree, cbs, max_area_frac = max_area_frac)$order,
                 max_richness  = greedy_area_coverage(cbs$matrix, max_area_frac = max_area_frac)$order)
  meas <- .eval_area_surrogacy(cbs, orders, sim$traits_measured, pca_axes, occbin_bins, max_area_frac = max_area_frac); meas$eval <- "measured"
  full <- .eval_area_surrogacy(cbs, orders, sim$traits_full,     pca_axes, occbin_bins, max_area_frac = max_area_frac); full$eval <- "full"
  out <- rbind(meas, full)
  out$n_measured <- n_measured; out$n_total <- n_total; out$sigma <- sigma
  out
}

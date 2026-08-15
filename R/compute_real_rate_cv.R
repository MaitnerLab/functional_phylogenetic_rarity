# Estimate real bird and mammal among-branch rate heterogeneity (CV of rates, length-weighted) to
# overlay on the continuous Figure 2, WITH an uncertainty band from two sources:
#   (1) phylogenetic uncertainty  - repeat across posterior trees;
#   (2) trait-sampling uncertainty - bootstrap across the measured traits (resample trait columns).
# Reconstruction uses Rphylopars EXACTLY as traittree::scale_branches_multidimensional does: one joint
# multivariate-BM fit per tree gives anc_recon (node states), and per branch b, trait j the squared
# change is d2[b,j] = (anc_recon[parent,j] - anc_recon[child,j])^2. The trait-scaled branch length is
# then sqrt(sum_j d2[b,j]) (Euclidean, matching traittree), so the per-branch rate for a trait set S is
# sum_{j in S} d2[b,j] / time_length_b. rate CV is length-weighted (weight = time branch length),
# matching the simulation's estimator and robust to short branches. One phylopars fit per tree makes
# the trait bootstrap cheap (resample d2 columns, replacement well-defined). Output: tables/real_rate_cv.csv.

suppressMessages({ library(ape); library(Rphylopars) })

n_trees <- 8           # posterior trees (phylogenetic uncertainty); each needs one phylopars fit
n_boot  <- 200         # trait-column bootstraps per tree (trait-sampling uncertainty)

taxa <- list(
  mammals = list(time = "phylogenies/mammal_trees.rds", traits = "trait_data/unique_traits/mammals.rds"),
  birds   = list(time = "phylogenies/bird_trees.rds",   traits = "trait_data/unique_traits/birds.rds"))

wcv    <- function(x, w){ m <- sum(w * x) / sum(w); sqrt(sum(w * (x - m)^2) / sum(w)) / m }
wsdlog <- function(x, w){ lx <- log(pmax(x, .Machine$double.eps)); m <- sum(w * lx) / sum(w)
                          sqrt(sum(w * (lx - m)^2) / sum(w)) }

per_tree <- function(tree, traits, trait_cols){
  tree <- keep.tip(tree, intersect(tree$tip.label, traits$species))
  td <- traits[traits$species %in% tree$tip.label, c("species", trait_cols)]
  # joint multivariate-BM reconstruction (Rphylopars, as in traittree). pheno_error = FALSE: there is
  # one observation per species, so the within-species (phenotypic) error term is not identifiable;
  # estimating it (the phylopars default) is a mis-specification here and is ~400x slower on large trees.
  ar <- Rphylopars::phylopars(trait_data = td, tree = tree, pheno_error = FALSE)$anc_recon
  n <- length(tree$tip.label); rownames(ar)[seq_len(n)] <- seq_len(n)
  i1 <- match(tree$edge[, 1], as.integer(rownames(ar)))
  i2 <- match(tree$edge[, 2], as.integer(rownames(ar)))
  d2 <- (ar[i1, trait_cols, drop = FALSE] - ar[i2, trait_cols, drop = FALSE])^2   # edges x traits
  tb <- tree$edge.length; ok <- tb > 0
  d2 <- d2[ok, , drop = FALSE]; tb <- tb[ok]
  point_rate <- rowSums(d2) / tb
  boots <- vapply(seq_len(n_boot), function(b){
    cols <- sample(seq_along(trait_cols), replace = TRUE)
    wcv(rowSums(d2[, cols, drop = FALSE]) / tb, tb)
  }, numeric(1))
  list(point_cv = wcv(point_rate, tb), point_sd = wsdlog(point_rate, tb), boots = boots)
}

out <- do.call(rbind, lapply(names(taxa), function(tx){
  cfg <- taxa[[tx]]; time_all <- readRDS(cfg$time)
  traits <- readRDS(cfg$traits); names(traits)[1] <- "species"
  traits$species <- gsub(" ", "_", traits$species)
  trait_cols <- setdiff(names(traits), "species")
  traits[trait_cols] <- lapply(traits[trait_cols], function(x) as.numeric(scale(log10(x))))
  traits <- traits[stats::complete.cases(traits[, trait_cols]), ]
  res <- lapply(seq_len(n_trees), function(i) per_tree(time_all[[i]], traits, trait_cols))
  point_cv <- vapply(res, function(r) r$point_cv, numeric(1))
  point_sd <- vapply(res, function(r) r$point_sd, numeric(1))
  all_boot <- unlist(lapply(res, function(r) r$boots))           # pooled tree x trait-bootstrap
  data.frame(taxon = tools::toTitleCase(tx), n_traits = length(trait_cols), n_trees = n_trees,
             rate_cv_mid = median(point_cv),
             rate_cv_lo  = as.numeric(quantile(all_boot, 0.10)),
             rate_cv_hi  = as.numeric(quantile(all_boot, 0.90)),
             rate_sd_mid = median(point_sd))
}))
write.csv(out, "tables/real_rate_cv.csv", row.names = FALSE)
print(out, row.names = FALSE, digits = 3)
cat("wrote tables/real_rate_cv.csv (mid = median across trees; band = 10-90% of pooled trait bootstraps)\n")

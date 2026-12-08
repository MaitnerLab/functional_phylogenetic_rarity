# Sensitivity of trait-scaled branch lengths to how unmeasured species are handled (SI section
# "Species without trait records"). The pipeline uses POINT predictions (Rphylopars best linear
# unbiased predictions: traittree::scale_branches_multidimensional), under which a species with no
# record in any trait sits at its parent node's reconstructed value and gets a terminal branch of
# zero. The alternative in the same framework draws JOINT POSTERIOR SAMPLES of all node and missing
# tip values (traittree::scale_branches_multidimensional_with_variation, conditioning by kriging)
# and averages downstream quantities over draws, so an unmeasured tip's terminal branch becomes its
# expected phenotypic change for its duration, but every uncertain branch is lengthened (the mean
# of a distance exceeds the distance of the means).
#
# For one replicate tree per class this script rescales both ways and compares branch lengths,
# evolutionary distinctiveness (ED, fair proportion) and the ED-functional uniqueness relationship
# for measured and unmeasured species. Preprocessing is identical to scripts 04/04b (log10, z-score,
# one row per species, no within-species error model). One difference for birds: the pipeline fits
# each tree on the complete 11,017-tip phylogeny and then prunes to the 10,048 mapped species (04c),
# whereas this script fits on the pruned tree, so its point-prediction tree is close to, not identical
# to, the saved pipeline tree (branch-length correlation 0.998 for replicate 1; printed at run time).
# Requires the SOURCE traittree (../traittree) for the posterior sampler; loaded with pkgload.
# Usage: Rscript 32_posterior_draw_sensitivity.R <mammals|birds> [n_draws=20] [tree_index=1]
suppressMessages({ library(ape); library(dplyr); library(caper); library(funrar) })
pkgload::load_all("../traittree", quiet = TRUE)
args <- commandArgs(trailingOnly = TRUE); taxon <- args[1]
n_draws <- if(length(args) >= 2) as.integer(args[2]) else 20L
ti <- if(length(args) >= 3) as.integer(args[3]) else 1L
n_sub <- if(length(args) >= 4) as.integer(args[4]) else NA_integer_     # optional species subsample for a smoke test
short <- c(mammals = "mammal", birds = "bird")[[taxon]]

# ---- data, preprocessed exactly as in 04/04b ------------------------------------------------
time_tree <- readRDS(sprintf("phylogenies/%s_trees.rds", short))[[ti]]
if(!is.na(n_sub)){ set.seed(99); time_tree <- keep.tip(time_tree, sample(time_tree$tip.label, n_sub)); cat("SMOKE TEST: subsampled to", n_sub, "species\n") }
tr <- readRDS(sprintf("trait_data/unique_traits/%s.rds", taxon))
if(taxon == "mammals"){
  tr <- tr %>% mutate(across(c(adult_body_mass_g, litter_or_clutch_size_n, adult_svl_cm, female_maturity_d, gestation_d,
                               litters_or_clutches_per_y, longevity_y, weaning_d), log10))
} else {
  tr <- tr %>% mutate(across(c(Beak.Depth, Beak.Length_Culmen, Hand.Wing.Index, Mass, Tail.Length, Tarsus.Length, Wing.Length), log10))
}
tr <- tr %>% rename(species = 1) %>% mutate(species = gsub(" ", "_", species)) %>% filter(species %in% time_tree$tip.label)
tr[2:ncol(tr)] <- scale(tr[2:ncol(tr)], center = TRUE, scale = TRUE)
n_meas <- setNames(rowSums(!is.na(tr[, -1])), tr$species)
measured <- setNames(time_tree$tip.label %in% names(n_meas)[n_meas > 0], time_tree$tip.label)
cat(taxon, ": tips", Ntip(time_tree), "; with a trait record", sum(measured), "; without", sum(!measured), "\n")

# ---- point predictions (the pipeline) and joint posterior draws ---------------------------------
t0 <- Sys.time()
# pheno_error = FALSE as in the pipeline (the trait tables hold one row per species, so no within-species
# error model is fitted)
point <- scale_branches_multidimensional(tree = time_tree, traits = tr, rate = FALSE, scale_traits = FALSE, pheno_error = FALSE)
cat(format(Sys.time(), "%H:%M:%S"), "point-prediction tree done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"); flush.console()
saved <- read.tree(sprintf("phylogenies/output/unique_traits/%s/%s_unique_traits%d.tre", taxon, taxon, ti))
if(setequal(saved$tip.label, point$tip.label)){
  m <- match(paste(point$edge[, 1], point$edge[, 2]), paste(saved$edge[, 1], saved$edge[, 2]))
  cat("check: correlation with the saved pipeline tree's branch lengths:", round(cor(point$edge.length, saved$edge.length[m]), 6), "\n") }
# Tips with no trait record get an explicit all-NA row for the draws. The fit is unchanged (checked: same
# covariance, likelihood and point-prediction tree), but without these rows traittree's posterior sampler
# takes a complete-data shortcut whenever the table has no NA and no repeat rows, and that shortcut
# returns NA for every node if some tips are absent from the table (the case for birds).
no_row <- setdiff(time_tree$tip.label, tr$species)
tr_draw <- tr; if(length(no_row) > 0){ pad <- tr[rep(NA_integer_, length(no_row)), ]; pad$species <- no_row; tr_draw <- rbind(tr, pad); rownames(tr_draw) <- NULL }
t0 <- Sys.time(); set.seed(1000 + ti)
draws <- scale_branches_multidimensional_with_variation(tree = time_tree, traits = tr_draw, rate = FALSE, n_trees = n_draws, scale_traits = FALSE, pheno_error = FALSE)
cat(format(Sys.time(), "%H:%M:%S"), n_draws, "posterior draws done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"); flush.console()

# ---- branch lengths ------------------------------------------------------------------------
L <- sapply(draws, function(p) p$edge.length)
if(anyNA(L)) stop("posterior draws contain NA branch lengths")
is_tip <- time_tree$edge[, 2] <= Ntip(time_tree)
edges <- data.frame(taxon = taxon, edge = seq_len(nrow(time_tree$edge)), terminal = is_tip,
                    species = ifelse(is_tip, time_tree$tip.label[time_tree$edge[, 2]], NA),
                    len_time = time_tree$edge.length, len_point = point$edge.length,
                    len_draw_mean = rowMeans(L), len_draw_sd = apply(L, 1, sd))
edges$measured <- ifelse(is_tip, measured[edges$species], NA)
write.csv(edges, sprintf("tables/posterior_draw_sensitivity_%s_edges.csv", taxon), row.names = FALSE)

# ---- ED on every tree, FU from the pipeline's imputed traits -----------------------------------
ed <- function(p) { e <- caper::ed.calc(p, polytomy.cf = "none")$spp; setNames(e$ED, e$species)[time_tree$tip.label] }
t0 <- Sys.time()
ed_time <- ed(time_tree); ed_point <- ed(point); ed_draw <- rowMeans(sapply(draws, ed))
cat(format(Sys.time(), "%H:%M:%S"), "ED on", n_draws + 2, "trees in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
imp <- readRDS(sprintf("trait_data/output/unique_traits/%s/%s_unique_traits%d.rds", taxon, taxon, ti))
imp <- imp[time_tree$tip.label, , drop = FALSE]
d <- compute_dist_matrix(imp, metric = "euclidean", center = FALSE, scale = FALSE)
fu <- uniqueness_tidy(com_df = data.frame(species = time_tree$tip.label, community = 1), sp_col = "species", dist_matrix = d)
fu <- setNames(fu$Ui, fu$species)[time_tree$tip.label]
term <- edges[edges$terminal, ]; term <- term[match(time_tree$tip.label, term$species), ]
sp <- data.frame(taxon = taxon, species = time_tree$tip.label, measured = unname(measured), n_traits_measured = unname(n_meas[time_tree$tip.label]),
                 term_time = term$len_time, term_point = term$len_point, term_draw_mean = term$len_draw_mean,
                 ed_time = unname(ed_time), ed_point = unname(ed_point), ed_draw = unname(ed_draw), fu = unname(fu))
sp$n_traits_measured[is.na(sp$n_traits_measured)] <- 0L
write.csv(sp, sprintf("tables/posterior_draw_sensitivity_%s_species.csv", taxon), row.names = FALSE)

# ---- summary ------------------------------------------------------------------------------------
top <- function(v, k = 100) names(sort(v, decreasing = TRUE))[1:k]
um <- !sp$measured
s <- data.frame(taxon = taxon, n_species = nrow(sp), n_unmeasured = sum(um), n_draws = n_draws, tree_index = ti,
  r_edge_point_draw_all = cor(edges$len_point, edges$len_draw_mean), r_edge_point_draw_internal = cor(edges$len_point[!is_tip], edges$len_draw_mean[!is_tip]),
  r_edge_point_draw_terminal_measured = cor(sp$term_point[!um], sp$term_draw_mean[!um]),
  ratio_total_length_draw_over_point = sum(edges$len_draw_mean) / sum(edges$len_point),
  ratio_terminal_measured_draw_over_point = median(sp$term_draw_mean[!um] / sp$term_point[!um]),
  term_point_unmeasured_median = median(sp$term_point[um]), term_draw_unmeasured_median = median(sp$term_draw_mean[um]), term_draw_measured_median = median(sp$term_draw_mean[!um]),
  r_term_draw_vs_time_unmeasured = cor(sp$term_draw_mean[um], sp$term_time[um]),
  r_ed_point_draw_all = cor(sp$ed_point, sp$ed_draw), r_ed_point_draw_measured = cor(sp$ed_point[!um], sp$ed_draw[!um]), r_ed_point_draw_unmeasured = cor(sp$ed_point[um], sp$ed_draw[um]),
  rho_ed_point_draw_all = cor(sp$ed_point, sp$ed_draw, method = "spearman"),
  r_ed_time_point = cor(sp$ed_time, sp$ed_point), r_ed_time_draw = cor(sp$ed_time, sp$ed_draw),
  r_fu_ed_time = cor(sp$fu, sp$ed_time), r_fu_ed_point = cor(sp$fu, sp$ed_point), r_fu_ed_draw = cor(sp$fu, sp$ed_draw),
  r_fu_ed_point_measured = cor(sp$fu[!um], sp$ed_point[!um]), r_fu_ed_draw_measured = cor(sp$fu[!um], sp$ed_draw[!um]),
  top100_overlap_point_draw = length(intersect(top(setNames(sp$ed_point, sp$species)), top(setNames(sp$ed_draw, sp$species)))),
  top100_unmeasured_point = sum(um[match(top(setNames(sp$ed_point, sp$species)), sp$species)]),
  top100_unmeasured_draw = sum(um[match(top(setNames(sp$ed_draw, sp$species)), sp$species)]),
  top100_unmeasured_time = sum(um[match(top(setNames(sp$ed_time, sp$species)), sp$species)]))
sf <- "tables/posterior_draw_sensitivity_summary.csv"
prev <- if(file.exists(sf)) read.csv(sf) else NULL; if(!is.null(prev)) prev <- prev[prev$taxon != taxon, ]
write.csv(rbind(prev, s), sf, row.names = FALSE)
print(t(round(s[, -1], 3))); cat("DONE", taxon, "\n")

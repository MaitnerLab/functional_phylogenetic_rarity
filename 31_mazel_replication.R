# Replication of Mazel et al. 2018 (Nat Commun 9:2888) on THEIR data, with our branch rescaling
# swapped in (W. Pearse's request: "show higher surrogacy even with only a few of the axes of
# functional traits available in the Mazel paper"). Same species, same four EltonTraits traits,
# same phylogenies (Faurby & Svenning 2015 mammals; Jetz et al. 2012 birds), same functional
# space (Gower distance -> PCoA axes to 70% variance -> convex-hull FRic), same surrogacy recipe
# (max-PD sets by their greedy, 1000 random sets, fractions 10..100%, integral index). The ONLY
# change is the tree: dated vs rescaled by (a) log body mass alone, (b) mass + diet, (c) all
# continuous EltonTraits axes. Fish are omitted (their trait data are available on request only).
#
# Their released functions (external/FD_PD_Max/FD_PD_Max_Functions) recompute the whole distance
# scan every step (O(n^3)); greedy_mmd_fast() below applies the identical selection rule (add the
# species farthest from the selected set, random tie-breaks) with an incremental running minimum
# (O(n^2)). `test` mode checks the two return the same sets under the same seed.
#
# Usage: Rscript 31_mazel_replication.R test
#        Rscript 31_mazel_replication.R run <mammals|birds> [n_trees=5] [n_random=1000] [n_pd_sets=3] [n_species_subsample] [max_axes=K]
# max_axes=K (key=value, any position) caps the number of PCoA axes. Mazel's 70% rule gives 4 axes for
# mammals but 8 for birds, and 8-D hull volumes of ~10,000 species take ~1 min each (>10,000 hulls
# are needed), so the bird run uses max_axes=6 (64% of variance); the retained share is printed.
suppressMessages({ library(ape); library(cluster); library(geometry); library(traittree) })
source("external/FD_PD_Max/FD_PD_Max_Functions")           # GreedyMMD, GreedyFD (Mazel et al.)
args <- commandArgs(trailingOnly = TRUE)
is_kv <- grepl("=", args, fixed = TRUE); kv <- args[is_kv]; args <- args[!is_kv]; mode <- args[1]   # (setdiff would drop repeated values)
max_axes <- if(any(startsWith(kv, "max_axes="))) as.integer(sub("max_axes=", "", kv[startsWith(kv, "max_axes=")])) else NA_integer_
fracs <- seq(0.1, 1, by = 0.1)
diet_cols <- c("Diet-Inv","Diet-Vend","Diet-Vect","Diet-Vfish","Diet-Vunk","Diet-Scav","Diet-Fruit","Diet-Nect","Diet-Seed","Diet-PlantO")

# ---- Mazel's max-PD greedy, incremental (same rule, same tie-breaking) --------------------------
greedy_mmd_fast <- function(D, k, tol = 1e-8){
  set1 <- arrayInd(which(abs(c(D) - max(D)) < tol), dim(D)); set1 <- set1[sample(seq_len(nrow(set1)), 1), ]
  set <- colnames(D)[set1]; mind <- pmin(D[set[1], ], D[set[2], ]); mind[set] <- -Inf
  while(length(set) < k){
    cand <- names(mind)[abs(mind - max(mind)) < tol]; nxt <- sample(cand, 1)
    set <- c(set, nxt); mind <- pmin(mind, D[nxt, ]); mind[nxt] <- -Inf
  }
  set
}
# ---- Mazel's max-FD greedy (penalised centroid distance), vectorised; deter = TRUE ---------------
greedy_fd_fast <- function(X, k, PenalK = 1, PenalY = 1, tol = 1e-8){
  D <- as.matrix(dist(X)); set1 <- arrayInd(which(abs(c(D) - max(D)) < tol), dim(D)); set1 <- set1[sample(seq_len(nrow(set1)), 1), ]
  set <- rownames(X)[set1]; insel <- rownames(X) %in% set; mind <- pmin(D[set[1], ], D[set[2], ])
  while(sum(insel) < k){
    cen <- colMeans(X[insel, , drop = FALSE]); dd <- sqrt(rowSums((X - matrix(cen, nrow(X), ncol(X), byrow = TRUE))^2))
    dd <- dd - PenalK * exp(-PenalY * mind); dd[insel] <- -Inf
    nxt <- sample(rownames(X)[abs(dd - max(dd)) < tol], 1)
    insel[rownames(X) == nxt] <- TRUE; set <- c(set, nxt); mind <- pmin(mind, D[nxt, ])
  }
  set
}
# qhull fails with a precision error (QH6271) on large point sets in 6-D (the full 9,993-bird set
# and a few large random subsets); on failure retry with joggled input ("QJ"), which perturbs the
# coordinates by ~1e-11 of their range and changes the volume negligibly. Failures are counted.
n_hull_fail <- 0L
hull_vol <- function(X){
  if(nrow(X) <= ncol(X)) return(0)
  v <- tryCatch(geometry::convhulln(X, "FA")$vol, error = function(e) NA_real_)
  if(is.na(v)){ n_hull_fail <<- n_hull_fail + 1L; v <- tryCatch(suppressMessages(geometry::convhulln(X, "FA QJ")$vol), error = function(e) NA_real_) }
  v
}
trapz <- function(x, y) sum(diff(x) * (head(y, -1) + tail(y, -1)) / 2)

# ---- self-test: fast versions reproduce Mazel's functions ---------------------------------------
if(mode == "test"){
  set.seed(1); tr <- rcoal(120); D <- cophenetic(tr)
  set.seed(7); a <- GreedyMMD(tr, 40); set.seed(7); b <- greedy_mmd_fast(D, 40)
  cat("GreedyMMD identical sets:", identical(a, b), "\n")
  X <- matrix(rnorm(120 * 3), 120, dimnames = list(tr$tip.label, NULL))
  set.seed(3); a <- suppressWarnings(capture.output(fa <- GreedyFD(as.data.frame(X), 30, penal = TRUE, deter = TRUE, PenalK = 1, PenalY = 1)))
  set.seed(3); fb <- greedy_fd_fast(X, 30, 1, 1)
  cat("GreedyFD identical sets:", identical(fa, fb), "\n"); quit(save = "no")
}

# ---- data per clade --------------------------------------------------------------------------
taxon <- args[2]; n_trees <- if(length(args) >= 3) as.integer(args[3]) else 5L
n_random <- if(length(args) >= 4) as.integer(args[4]) else 1000L; n_pd_sets <- if(length(args) >= 5) as.integer(args[5]) else 3L
et_file <- c(mammals = "trait_data/EltonTraits/MamFuncDat.txt", birds = "trait_data/EltonTraits/BirdFuncDat.txt")[[taxon]]
et <- read.delim(et_file, check.names = FALSE, stringsAsFactors = FALSE); et <- et[nzchar(et$Scientific), ]
et$key <- gsub(" ", "_", et$Scientific)

read_trees <- function(){
  if(taxon == "mammals"){ ln <- readLines("phylogenies/external/faurby_svenning_2015_mammals.nex", n = n_trees); lapply(ln, function(l) read.tree(text = l)) }
  else { f <- list.files("phylogenies/external", pattern = "^jetz.*(tre|nex)$", full.names = TRUE)[1]   # skip the jetz/ zip folder
         if(is.na(f)) stop("place the Jetz et al. 2012 bird trees in phylogenies/external/ as jetz*.nex or jetz*.tre")
         tt <- if(grepl("nex$", f)) read.nexus(f) else read.tree(f); tt[seq_len(min(n_trees, length(tt)))] }
}
trees <- read_trees(); common <- intersect(et$key, trees[[1]]$tip.label)
n_sub <- if(length(args) >= 6) as.integer(args[6]) else NA_integer_       # optional: subsample species for a smoke test
if(!is.na(n_sub)){ set.seed(99); common <- sort(sample(common, n_sub)); cat("SMOKE TEST: subsampled to", n_sub, "species\n") }
et <- et[match(common, et$key), ]
cat(taxon, ": species in both EltonTraits and tree 1:", length(common), "\n")

# Mazel's functional space: Gower on the four traits -> PCoA -> axes to 70% -> hull volume
mass <- log10(et[["BodyMass-Value"]])
if(taxon == "mammals"){
  fd_df <- data.frame(et[diet_cols], mass = mass, forstrat = factor(et[["ForStrat-Value"]]),
                      noct = et[["Activity-Nocturnal"]], crep = et[["Activity-Crepuscular"]], diur = et[["Activity-Diurnal"]])
  cont <- data.frame(et[setdiff(diet_cols, "Diet-Vunk")], mass = mass, check.names = FALSE)   # drop one diet column (sums to 100)
  subsets <- list(mass = "mass", mass_diet = names(cont))
} else {
  for_cols <- grep("^ForStrat-(wat|ground|under|mid|canopy|aerial)", names(et), value = TRUE)
  fd_df <- data.frame(et[diet_cols], mass = mass, et[for_cols], noct = et[["Nocturnal"]])
  cont <- data.frame(et[setdiff(diet_cols, "Diet-Vunk")], mass = mass, et[setdiff(for_cols, "ForStrat-aerial")], check.names = FALSE)
  subsets <- list(mass = "mass", mass_diet = c(setdiff(diet_cols, "Diet-Vunk"), "mass"), all = names(cont))
}
rownames(fd_df) <- rownames(cont) <- common
gd <- cluster::daisy(fd_df, metric = "gower"); pc <- cmdscale(gd, k = 8, eig = TRUE)
ev <- pc$eig[pc$eig > 0]; n_axes <- max(2, which(cumsum(ev) / sum(ev) >= 0.70)[1])
cat("PCoA axes needed for 70% of variance:", n_axes, "\n")
if(!is.na(max_axes) && n_axes > max_axes){ cat("capped at max_axes =", max_axes, "\n"); n_axes <- max_axes }
X <- pc$points[, seq_len(n_axes), drop = FALSE]
cat("axes used:", n_axes, " share of variance retained:", round(cumsum(ev)[n_axes] / sum(ev), 3), "\n"); rm(gd)

# tree-independent parts: random baseline and the max-FD ceiling (Mazel's GreedyFD, small parameter grid)
n <- length(common); ks <- pmax(n_axes + 1, round(fracs * n))
set.seed(11); fd_rand <- sapply(ks, function(k) replicate(n_random, hull_vol(X[sample(n, k), , drop = FALSE])))
fd_rand_mean <- colMeans(fd_rand, na.rm = TRUE); fd_full <- hull_vol(X)
cat("hulls that needed the joggle fallback so far:", n_hull_fail, "; random-set hulls still NA:", sum(is.na(fd_rand)), "\n")
set.seed(12); grid <- expand.grid(K = c(0.5, 1, 1.5), Y = c(0.5, 1, 1.5))
fd_max <- apply(sapply(seq_len(nrow(grid)), function(g){ o <- greedy_fd_fast(X, max(ks), grid$K[g], grid$Y[g]); sapply(ks, function(k) hull_vol(X[o[1:k], , drop = FALSE])) }), 1, max)
fd_max <- pmax(fd_max, fd_rand_mean); fd_max[length(ks)] <- fd_full
cat("ceiling vs random at 10% of pool:", signif(fd_max[1], 3), "vs", signif(fd_rand_mean[1], 3), "\n")

sai <- function(fd_pd){ r <- (fd_pd - fd_rand_mean) / (fd_max - fd_rand_mean); r[length(r)] <- 1; trapz(fracs, r) }
score_tree <- function(phy, label, rep){
  D <- cophenetic(phy)[common, common]
  do.call(rbind, lapply(seq_len(n_pd_sets), function(s){
    o <- greedy_mmd_fast(D, max(ks)); fd <- sapply(ks, function(k) hull_vol(X[o[1:k], , drop = FALSE]))
    data.frame(taxon = taxon, tree_rep = rep, tree_type = label, pd_set = s, sai = sai(fd),
               unreliable = mean(sapply(seq_along(ks), function(i) mean(fd_rand[, i] > fd[i], na.rm = TRUE))), t(setNames(fd, paste0("fd_", fracs * 100))))
  }))
}
out <- NULL
for(r in seq_along(trees)){
  phy <- keep.tip(trees[[r]], common); t0 <- Sys.time()
  out <- rbind(out, score_tree(phy, "time", r))
  for(sb in names(subsets)){
    tr_df <- data.frame(species = common, scale(cont[, subsets[[sb]], drop = FALSE]), check.names = FALSE)
    rs <- traittree::scale_branches_multidimensional(tree = phy, traits = tr_df, rate = FALSE, return_traits = TRUE)$tree
    out <- rbind(out, score_tree(rs, paste0("trait_", sb), r))
  }
  write.csv(out, sprintf("tables/mazel_replication_%s.csv", taxon), row.names = FALSE)
  cat(format(Sys.time(), "%H:%M:%S"), taxon, "tree", r, "done in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"); flush.console()
}
print(aggregate(cbind(sai, unreliable) ~ tree_type, data = out, FUN = function(v) round(mean(v), 3)))
cat("hulls that needed the joggle fallback in total:", n_hull_fail, "\nDONE", taxon, "\n")

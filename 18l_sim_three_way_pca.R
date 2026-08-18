# Supplementary Fig. (PCA-reduction robustness): the continuous three-way phase diagram (rate
# heterogeneity x sampling completeness, per functional metric) repeated for several numbers of
# retained PCA axes, INCLUDING no reduction at all. The main analysis reduces the functional space to
# 4 PCA axes before computing the metrics; here rows = number of retained axes (2, 3, 4, and no PCA =
# all traits). Because convex-hull FRic is intractable beyond ~6 dimensions (4D ~6s, 6D ~100s, 7D+
# aborts), the total trait pool is capped at 6 so that the no-PCA row is computable. Occupied-bin
# resolution is scaled so trait sets of differing dimensionality use a comparable total (~256 bins),
# as in the empirical analysis, isolating the effect of dimensionality from the effect of bin count.
# RESUMABLE: one job = (pca_axes, point); checkpoints to tables/sim_three_way_pca_raw.csv.
# Usage: Rscript 18l_sim_three_way_pca.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 400
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4

n_total <- 6L; n_tips <- 200L
pca_set <- c(2L, 3L, 4L, 6L)                       # 6 = no reduction (== n_total)
occbin_for <- function(D) max(2L, as.integer(round(256^(1 / D))))   # ~256 total bins across D axes

raw_file <- "tables/sim_three_way_pca_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$pca_axes, cache$point, sep = "|"))

design <- do.call(rbind, lapply(seq_along(pca_set), function(ri){
  pa <- pca_set[ri]; set.seed(80000 + ri)
  is0 <- runif(n_pts) < 0.12
  sigma <- ifelse(is0, 0, exp(runif(n_pts, log(0.02), log(3.0))))
  frac  <- runif(n_pts)
  data.frame(pca_axes = pa, occbin_bins = occbin_for(pa), point = seq_len(n_pts), sigma = sigma,
             n_measured = pmax(1L, pmin(n_total, as.integer(round(frac * n_total)))),
             seed = 8000000L + ri * 100000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$pca_axes, design$point, sep = "|") %in% done), ]
cat(sprintf("pca sim: %d axis settings x %d points = %d requested, %d cached, %d to run on %d cores\n",
            length(pca_set), n_pts, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed, pca_axes = g$pca_axes,
                                  occbin_bins = g$occbin_bins),
                    error = function(e) NULL)
      if(!is.null(r)){ r$pca_axes <- g$pca_axes; r$point <- g$point }
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

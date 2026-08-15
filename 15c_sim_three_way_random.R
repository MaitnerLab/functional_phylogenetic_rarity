# Broad random sample of the (rate heterogeneity, sampling completeness) plane for the CONTINUOUS
# Figure 2 (inferred method-preference boundaries). Instead of a grid of bins, we scatter points
# across the plane and later smooth them (R/build_fig_sim_phase_continuous.R) to infer where the
# preferred tool (time-scaled PD / trait-scaled PD / direct FD) changes.
#
# Rate heterogeneity follows an uncorrelated lognormal relaxed clock (three_way_one default): sigma is
# the SD of log branch-rate, so the realized CV of among-branch rates = sqrt(exp(sigma^2) - 1) and can
# reach realistic magnitudes (real bird/mammal CV ~ 2.5-2.9).
# Design choices that make the axes continuous and well-covered:
#   - large trait pool (n_total = 32) so measured fraction is near-continuous (2/32 .. 32/32);
#   - sigma drawn log-uniformly over [0.02, 1.8] (CV ~ 0.02 .. ~5, dense near 0 where the method
#     boundary lives) plus a share of exact-clock (sigma = 0) points;
#   - one replicate per point (many points + smoothing beats few points + many reps for a surface).
# The x-axis is the REALIZED coefficient of variation of among-branch rates (rate_cv, length-weighted),
# recorded per point, comparable to real phylogenies. RESUMABLE: checkpoint per chunk by point id.
# Usage: Rscript 15c_sim_three_way_random.R [n_points] [ncores] [tag]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 1000
ncores <- if(length(args) >= 2) as.integer(args[2]) else 3
tag    <- if(length(args) >= 3) args[3] else "logn"

n_total <- 32
n_tips  <- 200
frac_zero_sigma <- 0.12                 # share of points at exactly sigma = 0 (strict clock)
sigma_lo <- 0.02; sigma_hi <- 2.5       # SD of log-rate; realized length-weighted CV ~ 0.02 .. ~3.5

# deterministic design (so a resumed run reproduces the same points)
set.seed(20240807)
is_zero <- runif(n_pts) < frac_zero_sigma
sigma   <- ifelse(is_zero, 0, exp(runif(n_pts, log(sigma_lo), log(sigma_hi))))
frac    <- runif(n_pts)                                             # uniform sampling fraction
nmeas   <- pmax(2L, pmin(n_total, as.integer(round(frac * n_total))))
design  <- data.frame(point = seq_len(n_pts), sigma = sigma, n_measured = nmeas,
                      seed = 700000L + seq_len(n_pts))

raw_file <- sprintf("tables/sim_three_way_random_%s.csv", tag)
tmp_file <- paste0(raw_file, ".tmp")
read_cache <- function(){ f <- if(file.exists(raw_file)) raw_file else if(file.exists(tmp_file)) tmp_file else return(NULL)
  tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL) }
cache <- read_cache()
done  <- if(is.null(cache)) integer(0) else unique(cache$point)
todo  <- design[!(design$point %in% done), ]
cat(sprintf("random three-way [%s]: %d points, %d cached, %d to run on %d cores (n_total=%d)\n",
            tag, n_pts, n_pts - nrow(todo), nrow(todo), ncores, n_total))
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunk_size <- max(ncores * 3L, 12L)
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / chunk_size))
  for(ci in seq_along(chunks)){
    idx <- chunks[[ci]]
    res <- foreach(j = idx, .combine = rbind, .export = c("todo","n_tips","n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R")
      g <- todo[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed), error = function(e) NULL)
      if(!is.null(r)) r$point <- g$point
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d (%d pts); cache %d rows\n", ci, length(chunks), length(idx), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

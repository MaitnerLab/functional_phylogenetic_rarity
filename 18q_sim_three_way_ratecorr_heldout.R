# Held-out-target twin of 18h (Supplementary Fig. S2): the three-way phase diagram repeated across
# patterns of rate variation ACROSS TRAITS, but with every tool scored against the UNMEASURED traits
# only (eval_target = "heldout"; see 18p). Rate correlation among traits is the mechanism by which
# measured traits inform unmeasured ones, so this is the strictest version of the circularity check.
# In the main model (and Fig 2 / S1) all traits on a branch share one per-branch rate, so measured
# traits fully inform the rate of unmeasured ones. Here we vary among_trait_rho, the cross-trait
# correlation of per-branch rates: rho = 1 (all traits share a rate pattern, = main model) down to
# rho = 0 (each trait has its own independent rate pattern). Rows of the figure = rho.
# RESUMABLE: one job = (rho, point); checkpointed per chunk to tables/sim_three_way_ratecorr_heldout_raw.csv.
# Usage: Rscript 18q_sim_three_way_ratecorr_heldout.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 600
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4

n_total <- 32; n_tips <- 200
rhos <- c(1.0, 0.75, 0.5, 0.25, 0.0)

raw_file <- "tables/sim_three_way_ratecorr_heldout_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$rho, cache$point, sep = "|"))

design <- do.call(rbind, lapply(seq_along(rhos), function(ri){
  rho <- rhos[ri]; set.seed(50000 + ri)
  is0 <- runif(n_pts) < 0.12
  sigma <- ifelse(is0, 0, exp(runif(n_pts, log(0.02), log(3.0))))
  frac  <- runif(n_pts)
  data.frame(rho = rho, point = seq_len(n_pts), sigma = sigma,
             n_measured = pmax(2L, pmin(n_total - 2L, as.integer(round(frac * n_total)))),   # keep >= 2 traits to score
             seed = 6000000L + ri * 100000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$rho, design$point, sep = "|") %in% done), ]
cat(sprintf("ratecorr held-out sim: %d rho x %d points = %d requested, %d cached, %d to run on %d cores\n",
            length(rhos), n_pts, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

# ncores = 1 runs in-process (no socket workers), which is the robust choice when the machine is
# short of memory: a PSOCK worker that is killed takes the whole run down ("error reading from
# connection"), whereas the in-process loop just continues from its last checkpoint.
run_one <- function(g){
  r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                              sigma = g$sigma, seed = g$seed, among_trait_rho = g$rho,
                              include_sqrt_time = TRUE, include_corr = TRUE, eval_target = "heldout"),
                error = function(e) NULL)
  if(!is.null(r)){ r$rho <- g$rho; r$point <- g$point }
  r
}
if(nrow(todo)){
  if(ncores > 1){
    cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
    `%dopar%` <- foreach::`%dopar%`
  }
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- if(ncores > 1){
      foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_total", "run_one"),
              .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
        source("R/simulate_three_way.R"); run_one(sub[j, ]) }
    } else do.call(rbind, lapply(seq_len(nrow(sub)), function(j) run_one(sub[j, ])))
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

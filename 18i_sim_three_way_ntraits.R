# Supplementary Fig. S3: the continuous three-way phase diagram (rate heterogeneity x sampling
# completeness, per functional metric) repeated for several sizes of the TOTAL trait pool. Fig 2 uses
# 32 traits; here rows of the figure = the number of traits simulated (n_total), to confirm the
# preferred-tool boundaries do not depend on pool size. Functional metrics are still computed on 4 PCA
# axes, so the convex hull stays 4-dimensional and tractable regardless of n_total.
# RESUMABLE: one job = (n_total, point); checkpointed per chunk to tables/sim_three_way_ntraits_raw.csv.
# Usage: Rscript 18i_sim_three_way_ntraits.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 900
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4

n_tips <- 200
n_totals <- c(8L, 16L, 32L, 64L, 128L)

raw_file <- "tables/sim_three_way_ntraits_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$n_total, cache$point, sep = "|"))

design <- do.call(rbind, lapply(seq_along(n_totals), function(ri){
  nt <- n_totals[ri]; set.seed(60000 + ri)
  is0 <- runif(n_pts) < 0.12
  sigma <- ifelse(is0, 0, exp(runif(n_pts, log(0.02), log(3.0))))
  frac  <- runif(n_pts)
  data.frame(nt = nt, point = seq_len(n_pts), sigma = sigma,
             n_measured = pmax(1L, pmin(nt, as.integer(round(frac * nt)))),
             seed = 6000000L + ri * 100000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$nt, design$point, sep = "|") %in% done), ]
cat(sprintf("ntraits sim: %d pool sizes x %d points = %d requested, %d cached, %d to run on %d cores\n",
            length(n_totals), n_pts, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = g$nt, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed),
                    error = function(e) NULL)
      if(!is.null(r)) r$point <- g$point   # n_total is already a column in the output
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

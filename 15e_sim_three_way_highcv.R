# Targeted extension for the continuous Figure 2: add high rate-heterogeneity points (large sigma ->
# high realized CV of among-branch rates) to densify the sparse right edge of the phase diagram, so
# the inferred boundaries there (notably the dendrogram-FD down-turn) are data-supported and the axis
# can run out further with real support rather than extrapolation. Appends to an existing cache
# (default the adaptive one). RESUMABLE: high-CV points use ids >= 2001 and are checkpointed per chunk;
# on restart it counts how many are already present and continues to the target.
# Usage: Rscript 15e_sim_three_way_highcv.R [n_add] [ncores] [tag]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_add  <- if(length(args) >= 1) as.integer(args[1]) else 200
ncores <- if(length(args) >= 2) as.integer(args[2]) else 3
tag    <- if(length(args) >= 3) args[3] else "adapt"

n_total <- 32; n_tips <- 200
sigma_lo <- 2.0; sigma_hi <- 4.0          # high SD of log-rate -> realized CV roughly 3 .. 7
ID0 <- 2000L                              # high-CV point ids start at ID0 + 1

file <- sprintf("tables/sim_three_way_random_%s.csv", tag); tmp <- paste0(file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp, row.names = FALSE)
  if(file.exists(file)) file.remove(file); file.rename(tmp, file) }
cache <- if(file.exists(file)) read.csv(file, stringsAsFactors = FALSE) else
         if(file.exists(tmp))  read.csv(tmp,  stringsAsFactors = FALSE) else stop("no cache for tag ", tag)

# deterministic high-CV design (reproducible on resume)
set.seed(424242)
design_all <- data.frame(point = ID0 + seq_len(n_add),
                         sigma = exp(runif(n_add, log(sigma_lo), log(sigma_hi))))
design_all$n_measured <- pmax(2L, pmin(n_total, as.integer(round(runif(n_add) * n_total))))
design_all$seed <- 850000L + design_all$point
done <- unique(cache$point)
todo <- design_all[!(design_all$point %in% done), ]
cat(sprintf("high-CV extension [%s]: %d requested, %d present, %d to run on %d cores\n",
            tag, n_add, n_add - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores*3L, 12L)))
  for(ci in chunks){ sub <- todo[ci, ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub","n_tips","n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed), error = function(e) NULL)
      if(!is.null(r)) r$point <- g$point
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk of %d done; cache now %d rows\n", nrow(sub), nrow(cache)))
  }
}
cat("done:", file, "with", length(unique(cache$point)), "points\n")

# Area-level (spatial) version of Figure 2: the continuous three-way preferred-tool phase diagram
# (rate heterogeneity x sampling completeness, per functional metric), but with the three tools
# selecting GRID CELLS over simulated species ranges rather than individual species. Because the
# trait space is fully known in simulation, each tool is scored against the complete (measured +
# unmeasured) trait pool, the fair comparison the empirical area analysis cannot make. Broad random
# sample; boundaries inferred by GAM in build_fig_sim_phase_area.R.
# RESUMABLE: one job = one point; checkpointed per chunk to tables/sim_three_way_area_raw.csv and
# skipped on restart. Usage: Rscript 18g_sim_three_way_area.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way_area.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 1200
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4
# do_blend adds the two blended-distance arms (dated tree and rescaled tree, both at a mixing weight
# of 0.25, converted to trees by UPGMA) and writes to a separate file so the existing SI area result
# is left intact.
do_blend <- if(length(args) >= 3) as.logical(args[3]) else FALSE

n_total <- 32; n_tips <- 200; grid <- 16L

raw_file <- if(do_blend) "tables/sim_area_blend_raw.csv" else "tables/sim_three_way_area_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) integer(0) else unique(cache$point)

# deterministic design (reproducible on resume): log-uniform sigma with a clock spike, uniform frac
set.seed(40000)
is0   <- runif(n_pts) < 0.12
sigma <- ifelse(is0, 0, exp(runif(n_pts, log(0.02), log(3.0))))
frac  <- runif(n_pts)
design <- data.frame(point = seq_len(n_pts), sigma = sigma,
                     n_measured = pmax(2L, pmin(n_total, as.integer(round(frac * n_total)))),
                     seed = 400000L + seq_len(n_pts))
todo <- design[!(design$point %in% done), ]
cat(sprintf("area sim: %d points requested, %d cached, %d to run on %d cores\n",
            nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_total", "grid","do_blend"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way_area.R"); g <- sub[j, ]
      r <- tryCatch(three_way_area_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                       sigma = g$sigma, seed = g$seed, grid = grid,
                                       include_blend = do_blend),
                    error = function(e) NULL)
      if(!is.null(r)) r$point <- g$point
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

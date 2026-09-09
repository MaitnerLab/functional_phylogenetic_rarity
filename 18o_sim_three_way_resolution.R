# Supplementary Fig.: the continuous three-way phase diagram (rate heterogeneity x sampling
# completeness, per functional metric) repeated across levels of PHYLOGENETIC RESOLUTION. Fig 2 uses
# a fully resolved tree; here rows of the figure = the fraction of internal nodes that are resolved
# (0, 25, 50, 75, 100%). Traits and the true functional space are simulated on the fully resolved
# tree, then internal nodes are randomly collapsed (tip depths preserved, so the dated tree stays
# ultrametric and only branching ORDER is lost) before the phylogenetic tools see the tree; the
# trait-scaled tree is rebuilt from the measured traits on the collapsed topology. n_total = 32
# (as in Fig 2); metrics on 4 PCA axes.
# RESUMABLE: one job = (resolution, point); checkpointed per chunk to tables/sim_three_way_resolution_raw.csv.
# Usage: Rscript 18o_sim_three_way_resolution.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 900
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4

n_tips  <- 200
n_total <- 32L
res_levels <- c(0, 0.25, 0.5, 0.75, 1)

raw_file <- "tables/sim_three_way_resolution_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$phylo_resolution, cache$point, sep = "|"))

design <- do.call(rbind, lapply(seq_along(res_levels), function(ri){
  res <- res_levels[ri]; set.seed(70000 + ri)
  is0 <- runif(n_pts) < 0.12
  sigma <- ifelse(is0, 0, exp(runif(n_pts, log(0.02), log(3.0))))
  frac  <- runif(n_pts)
  data.frame(res = res, point = seq_len(n_pts), sigma = sigma,
             n_measured = pmax(1L, pmin(n_total, as.integer(round(frac * n_total)))),
             seed = 7000000L + ri * 100000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$res, design$point, sep = "|") %in% done), ]
cat(sprintf("resolution sim: %d levels x %d points = %d requested, %d cached, %d to run on %d cores\n",
            length(res_levels), n_pts, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, phylo_resolution = g$res, seed = g$seed),
                    error = function(e) NULL)
      if(!is.null(r)){ r$phylo_resolution <- g$res; r$point <- g$point }
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

# Figure 2 sweep scored against the UNMEASURED traits only (Supplementary: answer to the circularity
# concern raised by C. Violle, Nov 2026). In the main sweep every tool is scored against the full
# trait pool, measured plus unmeasured, so part of the trait-scaled tree's margin could be the tree
# returning the traits it was built from. Here the evaluation target is the held-out traits alone,
# which the trait-scaled tree and the direct-FD tool never see; the time-scaled tree is unchanged.
# Any margin the trait-scaled tree keeps is therefore information about axes it was never given.
#
# Design is the uniform one of 18m (rate CV ~ U(0, 5.5), coverage ~ U(0, 1)), so win shares are
# quotable; coverage is capped at n_total - 2 so at least two traits remain to be scored. The
# correlation (species-ranking) target is recorded as well, which is the simulation twin of the
# empirical held-out test in 21_leave_k_out_surrogacy.R. RESUMABLE: checkpoint per chunk by point.
# Usage: Rscript 18p_sim_three_way_heldout.R [n_points] [ncores] [tag] [n_total]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 400
ncores <- if(length(args) >= 2) as.integer(args[2]) else 3
tag    <- if(length(args) >= 3) args[3] else "heldout"
n_total <- if(length(args) >= 4) as.integer(args[4]) else 32L
n_tips  <- 200
cv_max  <- 5.5

set.seed(20240807)
cv_target <- runif(n_pts, 0, cv_max)
sigma     <- sqrt(log(1 + cv_target^2))
frac      <- runif(n_pts)
nmeas     <- pmax(2L, pmin(n_total - 2L, as.integer(round(frac * n_total))))
design    <- data.frame(point = seq_len(n_pts), sigma = sigma, n_measured = nmeas,
                        seed = 950000L + seq_len(n_pts))

raw_file <- sprintf("tables/sim_three_way_random_%s.csv", tag)
tmp_file <- paste0(raw_file, ".tmp")
read_cache <- function(){ f <- if(file.exists(raw_file)) raw_file else if(file.exists(tmp_file)) tmp_file else return(NULL)
  tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL) }
cache <- read_cache()
done  <- if(is.null(cache)) integer(0) else unique(cache$point)
todo  <- design[!(design$point %in% done), ]
cat(sprintf("held-out sweep [%s]: %d points, %d cached, %d to run on %d cores (n_total=%d)\n",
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
                                  sigma = g$sigma, seed = g$seed, include_sqrt_time = TRUE,
                                  include_corr = TRUE, eval_target = "heldout"),
                    error = function(e) NULL)
      if(!is.null(r)) r$point <- g$point
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d (%d pts); cache %d rows | %s\n", ci, length(chunks), length(idx),
                nrow(cache), format(Sys.time(), "%H:%M:%S")))
    flush.console()
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

if(!is.null(cache) && nrow(cache)){
  tools <- c("auc_time","auc_time_sqrt","auc_trait","auc_fd")
  w <- apply(cache[, tools], 1, function(r) tools[which.max(r)])
  cat("\nACCUMULATION, held-out target: win share over", nrow(cache), "rows\n"); print(round(prop.table(table(w)), 3))
  one <- cache[cache$metric == "fric", ]
  ct <- c("corr_time","corr_time_sqrt","corr_trait","corr_fd")
  wc <- apply(one[, ct], 1, function(r) ct[which.max(r)])
  cat("\nRANKING (correlation with held-out NN uniqueness): win share over", nrow(one), "points\n"); print(round(prop.table(table(wc)), 3))
  cat("\nmean correlation by coverage band:\n")
  one$band <- cut(one$frac_measured, c(0, .25, .5, .75, 1))
  print(aggregate(one[, ct], list(coverage = one$band), function(x) round(mean(x), 3)))
}

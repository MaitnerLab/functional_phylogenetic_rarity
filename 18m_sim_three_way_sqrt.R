# Four-way version of the Figure 2 sweep: the three tools of 18c plus a SQUARE-ROOT-OF-TIME arm.
#
# Motivation: under Brownian motion the expected Euclidean phenotypic displacement along a branch
# grows with the square root of its duration, not linearly, so a dated tree is a misspecified scale
# for phenotypic difference even under a strict clock (Letten & Cornwell 2015, Methods Ecol. Evol.
# 6:439-444, who square-root the phylogenetic distance matrix for the same reason). The obvious
# question is whether correcting that functional form alone, using no trait data at all, is enough.
# On real data it is not (see 21_leave_k_out_surrogacy.R); this run asks the same question across
# the whole (rate heterogeneity x trait coverage) plane.
#
# Design is deliberately identical to 18c_sim_three_way_random.R so the regions are comparable; the
# only change is include_sqrt_time = TRUE, which adds a fourth greedy ordering per point.
# RESUMABLE: checkpoint per chunk by point id.
# Usage: Rscript 18m_sim_three_way_sqrt.R [n_points] [ncores] [tag] [design] [do_blend] [n_total]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 400
ncores <- if(length(args) >= 2) as.integer(args[2]) else 3
tag    <- if(length(args) >= 3) args[3] else "sqrt"
design_type <- if(length(args) >= 4) args[4] else "logn"
do_blend    <- if(length(args) >= 5) as.logical(args[5]) else FALSE
# n_total is the size of the trait POOL, i.e. how much functional space exists to be missed. The
# real trait sets have 7 to 8 traits, the main sweep uses 32; running both is what separates "the
# tree carries unmeasured axes" from "the target was nearly measurable all along".
n_total <- if(length(args) >= 6) as.integer(args[6]) else 32L
trait_cor <- if(length(args) >= 7) as.numeric(args[7]) else 0   # among-trait correlation (redundancy)
n_tips  <- 200
frac_zero_sigma <- 0.12
sigma_lo <- 0.02; sigma_hi <- 2.5
cv_max  <- 5.5                       # matches the plotted domain of the phase diagram

# Two designs.
#  "logn"       reproduces 18c: sigma log-uniform, which piles points at low rate CV. Good for
#               resolving boundaries, useless for estimating how much of the PLANE each tool wins.
#  "uniform_cv" samples the plane uniformly: rate CV ~ U(0, cv_max) and coverage ~ U(0, 1). Under an
#               uncorrelated lognormal relaxed clock the realized CV of among-branch rates is
#               sqrt(exp(sigma^2) - 1), so a target CV inverts exactly to sigma = sqrt(log(1 + CV^2)).
#               Use this design, not the other, when quoting a win share.
set.seed(20240807)
if(design_type == "uniform_cv"){
  cv_target <- runif(n_pts, 0, cv_max)
  sigma     <- sqrt(log(1 + cv_target^2))
} else {
  is_zero <- runif(n_pts) < frac_zero_sigma
  sigma   <- ifelse(is_zero, 0, exp(runif(n_pts, log(sigma_lo), log(sigma_hi))))
}
frac    <- runif(n_pts)
nmeas   <- pmax(2L, pmin(n_total, as.integer(round(frac * n_total))))
design  <- data.frame(point = seq_len(n_pts), sigma = sigma, n_measured = nmeas,
                      seed = 900000L + seq_len(n_pts))
cat("design:", design_type, "| sigma range", sprintf("%.3f to %.3f", min(sigma), max(sigma)), "\n")

raw_file <- sprintf("tables/sim_three_way_random_%s.csv", tag)
tmp_file <- paste0(raw_file, ".tmp")
read_cache <- function(){ f <- if(file.exists(raw_file)) raw_file else if(file.exists(tmp_file)) tmp_file else return(NULL)
  tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL) }
cache <- read_cache()
done  <- if(is.null(cache)) integer(0) else unique(cache$point)
todo  <- design[!(design$point %in% done), ]
cat(sprintf("four-way sweep [%s]: %d points, %d cached, %d to run on %d cores (n_total=%d)\n",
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
                                  trait_cor = trait_cor,
                                  include_blend = do_blend, include_corr = do_blend,
                                  include_cv_blend = do_blend),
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

# quick read-out: how often is each tool the best, and how often does sqrt(time) beat plain time?
if(!is.null(cache) && nrow(cache)){
  tools <- c("auc_time","auc_time_sqrt","auc_trait","auc_fd")
  if(do_blend) tools <- c(tools, "auc_blend_time_a12","auc_blend_time_a25","auc_blend_trait_a25")
  w <- apply(cache[, tools], 1, function(r) tools[which.max(r)])
  cat("\nwin share over", nrow(cache), "rows:\n"); print(round(prop.table(table(w)), 3))
  cat("\nsqrt(time) beats plain time in", round(mean(cache$auc_time_sqrt > cache$auc_time), 3), "of rows\n")
  cat("sqrt(time) is the outright winner in", round(mean(w == "auc_time_sqrt"), 3), "of rows\n")
}

# Four-way version of the Figure 3 sweep: the three tools of 18c plus a SQUARE-ROOT-OF-TIME arm,
# and, in one of the runs below, the blend arms.
#
# Motivation: under Brownian motion the expected Euclidean phenotypic displacement along a branch
# grows with the square root of its duration, not linearly, so a dated tree is a misspecified scale
# for phenotypic difference even under a strict clock (Letten & Cornwell 2015, Methods Ecol. Evol.
# 6:439-444, who square-root the phylogenetic distance matrix for the same reason). The obvious
# question is whether correcting that functional form alone, using no trait data at all, is enough.
# On real data it is not (see 21_leave_k_out_surrogacy.R); these runs ask the same question across
# the whole (rate heterogeneity x trait coverage) plane.
#
# SELF-CONTAINED: this one script produces every table the manuscript takes from it. The runs are
# defined in `runs` below and executed one after another; nothing has to be passed on the command
# line. Each run is deterministic (one fixed seed per simulated point, so the result does not
# depend on the number of cores) and RESUMABLE (checkpoint per chunk by point id; a finished run is
# skipped).
#
# Usage: Rscript 18m_sim_three_way_sqrt.R [ncores=3] [out_dir=tables] [runs=all]
#   out_dir  write somewhere other than tables/ to re-run from scratch without touching the
#            committed results, e.g. to check that they reproduce
#   runs     comma-separated subset of the run names below, e.g. sqrt,unif

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

# ---- the runs -------------------------------------------------------------------------------------
# n_pts      number of simulated assemblages (points in the plane)
# design     how the plane is sampled:
#   "logn"       reproduces 18c: sigma log-uniform, which piles points at low rate CV. Good for
#                resolving boundaries, useless for estimating how much of the PLANE each tool wins.
#   "uniform_cv" samples the plane uniformly: rate CV ~ U(0, cv_max) and coverage ~ U(0, 1). Under
#                an uncorrelated lognormal relaxed clock the realized CV of among-branch rates is
#                sqrt(exp(sigma^2) - 1), so a target CV inverts exactly to
#                sigma = sqrt(log(1 + CV^2)). Use this design, not the other, when quoting a share.
# blend      also score the blended distances (fixed and cross-validated weights) and the
#            species-ranking objective
# n_total    size of the trait POOL, i.e. how much functional space exists to be missed. The real
#            trait sets have 7 to 8 traits, the main sweep uses 32.
# trait_cor  correlation among the simulated traits (redundancy); 0 = independent
runs <- list(
  # Supplementary Fig. S7 (R/build_fig_sim_phase_sqrt.R): same design as Fig. 3, plus sqrt(time)
  sqrt      = list(n_pts = 400L, design = "logn",       blend = FALSE, n_total = 32L, trait_cor = 0),
  # shares quoted for the descriptions of Fig. 3 (R/estimate_phase_shares.R unif)
  unif      = list(n_pts = 400L, design = "uniform_cv", blend = FALSE, n_total = 32L, trait_cor = 0),
  # Fig. 4 and the shares that include blends (R/build_fig_objectives.R)
  metriccv2 = list(n_pts = 250L, design = "uniform_cv", blend = TRUE,  n_total = 16L, trait_cor = 0)
)

args    <- commandArgs(trailingOnly = TRUE)
ncores  <- if(length(args) >= 1) as.integer(args[1]) else 3L
out_dir <- if(length(args) >= 2) args[2] else "tables"
which_runs <- if(length(args) >= 3 && args[3] != "all") strsplit(args[3], ",")[[1]] else names(runs)
stopifnot(all(which_runs %in% names(runs)))
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

n_tips  <- 200
frac_zero_sigma <- 0.12
sigma_lo <- 0.02; sigma_hi <- 2.5
cv_max  <- 5.5                       # matches the plotted domain of the phase diagram

make_design <- function(cfg){
  set.seed(20240807)
  n_pts <- cfg$n_pts
  if(cfg$design == "uniform_cv"){
    cv_target <- runif(n_pts, 0, cv_max)
    sigma     <- sqrt(log(1 + cv_target^2))
  } else {
    is_zero <- runif(n_pts) < frac_zero_sigma
    sigma   <- ifelse(is_zero, 0, exp(runif(n_pts, log(sigma_lo), log(sigma_hi))))
  }
  frac  <- runif(n_pts)
  nmeas <- pmax(2L, pmin(cfg$n_total, as.integer(round(frac * cfg$n_total))))
  data.frame(point = seq_len(n_pts), sigma = sigma, n_measured = nmeas, seed = 900000L + seq_len(n_pts))
}

run_design <- function(tag, cfg, ncores, out_dir){
  design <- make_design(cfg)
  cat(sprintf("\n==== run [%s]: design %s | sigma range %.3f to %.3f ====\n", tag, cfg$design,
              min(design$sigma), max(design$sigma)))
  raw_file <- file.path(out_dir, sprintf("sim_three_way_random_%s.csv", tag))
  tmp_file <- paste0(raw_file, ".tmp")
  read_cache <- function(){ f <- if(file.exists(raw_file)) raw_file else if(file.exists(tmp_file)) tmp_file else return(NULL)
    tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL) }
  checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
    if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
  cache <- read_cache()
  done  <- if(is.null(cache)) integer(0) else unique(cache$point)
  todo  <- design[!(design$point %in% done), ]
  cat(sprintf("four-way sweep [%s]: %d points, %d cached, %d to run on %d cores (n_total=%d)\n",
              tag, cfg$n_pts, cfg$n_pts - nrow(todo), nrow(todo), ncores, cfg$n_total))

  if(nrow(todo)){
    cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
    `%dopar%` <- foreach::`%dopar%`
    chunk_size <- max(ncores * 3L, 12L)
    chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / chunk_size))
    for(ci in seq_along(chunks)){
      idx <- chunks[[ci]]
      res <- foreach(j = idx, .combine = rbind, .export = c("n_tips"),
                     .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
        source("R/simulate_three_way.R")
        g <- todo[j, ]
        r <- tryCatch(three_way_one(n_tips = n_tips, n_total = cfg$n_total, n_measured = g$n_measured,
                                    sigma = g$sigma, seed = g$seed, include_sqrt_time = TRUE,
                                    trait_cor = cfg$trait_cor,
                                    include_blend = cfg$blend, include_corr = cfg$blend,
                                    include_cv_blend = cfg$blend),
                      error = function(e) NULL)
        if(!is.null(r)) r$point <- g$point
        r
      }
      if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
      cat(sprintf("  chunk %d/%d (%d pts); cache %d rows | %s\n", ci, length(chunks), length(idx),
                  if(is.null(cache)) 0L else nrow(cache), format(Sys.time(), "%H:%M:%S")))
      flush.console()
    }
  }
  cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

  # quick read-out: how often is each tool the best, and how often does sqrt(time) beat plain time?
  if(!is.null(cache) && nrow(cache)){
    tools <- c("auc_time","auc_time_sqrt","auc_trait","auc_fd")
    if(cfg$blend) tools <- c(tools, "auc_blend_time_a12","auc_blend_time_a25","auc_blend_trait_a25")
    w <- apply(cache[, tools], 1, function(r) tools[which.max(r)])
    cat("\nwin share over", nrow(cache), "rows:\n"); print(round(prop.table(table(w)), 3))
    cat("\nsqrt(time) beats plain time in", round(mean(cache$auc_time_sqrt > cache$auc_time), 3), "of rows\n")
    cat("sqrt(time) is the outright winner in", round(mean(w == "auc_time_sqrt"), 3), "of rows\n")
  }
  invisible(cache)
}

for(tag in which_runs) run_design(tag, runs[[tag]], ncores, out_dir)
cat("\nDONE 18m_sim_three_way_sqrt:", paste(which_runs, collapse = ", "), "\n")

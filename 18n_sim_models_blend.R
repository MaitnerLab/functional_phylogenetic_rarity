# Does the OBJECTIVE-DEPENDENCE hold across models of trait evolution?
#
# The four-way comparison established that which route to combining traits and phylogeny is preferred
# depends on the objective: rescaling for accumulating diversity, blending for ranking species. That
# result currently rests on one condition set (Brownian traits, lognormal rate variation, Yule trees).
# The six existing robustness sweeps do not test it, because they compare only the three descriptions
# that need no free parameter, which is the right scope for a branch-length claim but not for this one.
#
# This driver repeats the four-way comparison, scored under BOTH objectives, across the same five
# trait-evolution models used in the main robustness figure. If the objective-dependence reverses
# under strong stabilising selection or an early burst, the Discussion cannot state it as a general
# rule.
#
# Uniform design (rate CV ~ U(0, 5.5), coverage ~ U(0, 1)) so win shares are quotable.
# RESUMABLE: one job = (model, point), checkpointed per chunk.
# Usage: Rscript 18n_sim_models_blend.R [n_points_per_model] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 120
ncores <- if(length(args) >= 2) as.integer(args[2]) else 3

n_total <- 16; n_tips <- 200; cv_max <- 5.5
models <- list(
  list(m = "Brownian motion",    rate = "lognormal",     trait = "BM"),
  list(m = "Ornstein-Uhlenbeck", rate = "lognormal",     trait = "OU"),
  list(m = "Early burst",        rate = "lognormal",     trait = "EB"),
  list(m = "Two-rate",           rate = "lognormal",     trait = "two_rate"),
  list(m = "Rate-as-a-trait BM", rate = "bm_rate_trait", trait = "BM"))

raw_file <- "tables/sim_models_blend_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$model, cache$point, sep = "|"))

design <- do.call(rbind, lapply(seq_along(models), function(mi){
  cfg <- models[[mi]]; set.seed(41000 + mi)
  # invert the lognormal clock so realized rate CV is uniform on the plotted domain; the
  # rate-as-a-trait backbone has its own sigma scale and is sampled log-uniformly instead
  if(cfg$rate == "lognormal"){
    sigma <- sqrt(log(1 + runif(n_pts, 0, cv_max)^2))
  } else {
    sigma <- exp(runif(n_pts, log(0.005), log(0.35)))
  }
  data.frame(model = cfg$m, rate = cfg$rate, trait = cfg$trait, point = seq_len(n_pts),
             sigma = sigma, n_measured = pmax(2L, pmin(n_total, as.integer(round(runif(n_pts) * n_total)))),
             seed = 410000L + mi * 10000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$model, design$point, sep = "|") %in% done), ]
cat(sprintf("models x blend: %d jobs, %d cached, %d to run on %d cores\n",
            nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){
    idx <- chunks[[ci]]
    res <- foreach(j = idx, .combine = rbind,
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R")
      g <- todo[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed,
                                  rate_model = g$rate, trait_model = g$trait,
                                  include_sqrt_time = TRUE, include_blend = TRUE,
                                  include_corr = TRUE, include_cv_blend = TRUE),
                    error = function(e) NULL)
      if(!is.null(r)){ r$model <- g$model; r$point <- g$point }
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d; cache %d rows | %s\n", ci, length(chunks), nrow(cache),
                format(Sys.time(), "%H:%M:%S"))); flush.console()
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

# SI robustness version of Figure 2: the continuous three-way preferred-tool phase diagram (rate
# heterogeneity x sampling completeness, per functional metric) repeated for several trait-evolution
# models. Same rate-heterogeneity backbone as Fig 2 (so the rate-CV x-axis is comparable across rows);
# the trait-evolution process is swapped per model. Rows: Brownian motion (= main Fig 2), Ornstein-
# Uhlenbeck, early burst, two-rate, and the original rate-as-a-trait BM (different rate backbone).
# Broad random sample per model; boundaries inferred by GAM in build_fig_sim_phase_models.R.
# RESUMABLE: one job = (model, point); checkpointed per chunk to tables/sim_three_way_models_raw.csv
# and skipped on restart. Usage: Rscript 18f_sim_three_way_models.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 700
ncores <- if(length(args) >= 2) as.integer(args[2]) else 3

n_total <- 32; n_tips <- 200
models <- list(
  list(m = "Brownian motion",    rate = "lognormal",     trait = "BM"),
  list(m = "Ornstein-Uhlenbeck", rate = "lognormal",     trait = "OU"),
  list(m = "Early burst",        rate = "lognormal",     trait = "EB"),
  list(m = "Two-rate",           rate = "lognormal",     trait = "two_rate"),
  list(m = "Rate-as-a-trait BM", rate = "bm_rate_trait", trait = "BM"))

raw_file <- "tables/sim_three_way_models_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$model, cache$point, sep = "|"))

# deterministic per-model design (reproducible on resume)
design <- do.call(rbind, lapply(seq_along(models), function(mi){
  cfg <- models[[mi]]; set.seed(30000 + mi)
  is0 <- runif(n_pts) < 0.12
  lo <- if(cfg$rate == "lognormal") 0.02 else 0.005
  hi <- if(cfg$rate == "lognormal") 2.5  else 0.35
  sigma <- ifelse(is0, 0, exp(runif(n_pts, log(lo), log(hi))))
  frac  <- runif(n_pts)
  data.frame(model = cfg$m, rate = cfg$rate, trait = cfg$trait, point = seq_len(n_pts),
             sigma = sigma, n_measured = pmax(2L, pmin(n_total, as.integer(round(frac * n_total)))),
             seed = 300000L + mi * 100000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$model, design$point, sep = "|") %in% done), ]
cat(sprintf("models sim: %d models x %d points = %d requested, %d cached, %d to run on %d cores\n",
            length(models), n_pts, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed, rate_model = g$rate, trait_model = g$trait),
                    error = function(e) NULL)
      if(!is.null(r)){ r$model <- g$model; r$point <- g$point }
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

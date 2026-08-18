# Phase B: ADAPTIVE refinement of the continuous Figure 2. Seeds from the broad random sample
# (18c -> ..._logn.csv) and adds points where the preferred-tool boundary is most uncertain (the
# leading two tools' smoothed surrogacy surfaces are closest), so the GAM has dense data along the
# boundaries and the inferred curves stop wiggling. A fraction of each batch is placed uniformly so
# global coverage is maintained.
#
# RESUMABLE: works toward a TARGET number of adaptive points beyond the seed, in batches (GAMs refit
# between batches on the growing sample). Each batch runs in chunks and CHECKPOINTS after every chunk,
# so an interruption loses at most one chunk; on restart it counts adaptive points already cached and
# continues to the target (no over-sampling). Render with build_fig_sim_phase_continuous.R adapt.
# Usage: Rscript 18d_sim_three_way_adaptive.R [target_adaptive] [batch_size] [ncores]

library(parallel); library(foreach); library(doParallel); library(dplyr); library(mgcv)
source("R/simulate_three_way.R")

args    <- commandArgs(trailingOnly = TRUE)
target  <- if(length(args) >= 1) as.integer(args[1]) else 600   # adaptive points beyond the seed
batch   <- if(length(args) >= 2) as.integer(args[2]) else 150   # points per batch (GAMs refit each batch)
ncores  <- if(length(args) >= 3) as.integer(args[3]) else 3

n_total <- 32; n_tips <- 200
sigma_lo <- 0.02; sigma_hi <- 2.5
frac_boundary <- 0.8
metrics <- c("fric","occbin","fd_dendro")
clip <- function(x, lo=-1, hi=2) pmin(pmax(x, lo), hi)

seed_file  <- "tables/sim_three_way_random_logn.csv"
adapt_file <- "tables/sim_three_way_random_adapt.csv"
tmp_file   <- paste0(adapt_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(adapt_file)) file.remove(adapt_file); file.rename(tmp_file, adapt_file) }

seed_max <- max(read.csv(seed_file, stringsAsFactors = FALSE)$point)   # seed points are 1..seed_max
cache <- if(file.exists(adapt_file)) read.csv(adapt_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file))   read.csv(tmp_file,   stringsAsFactors = FALSE) else
         read.csv(seed_file, stringsAsFactors = FALSE)
if(!file.exists(adapt_file)) checkpoint(cache)
n_adapt <- function() length(unique(cache$point[cache$point > seed_max]))

with_surr <- function(d){ d$denom <- d$auc_ceil - d$auc_random
  d$st <- clip((d$auc_time - d$auc_random)/d$denom); d$sr <- clip((d$auc_trait - d$auc_random)/d$denom)
  d$sf <- clip((d$auc_fd - d$auc_random)/d$denom); d[is.finite(d$st)&is.finite(d$sr)&is.finite(d$sf)&d$denom>0, ] }

# one persistent worker pool for the whole run
cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
`%dopar%` <- foreach::`%dopar%`
run_design <- function(design){                    # runs a design in chunks, checkpointing each chunk
  chunks <- split(seq_len(nrow(design)), ceiling(seq_len(nrow(design)) / max(ncores*3L, 12L)))
  for(ci in chunks){ sub <- design[ci, ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub","n_tips","n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed), error = function(e) NULL)
      if(!is.null(r)) r$point <- g$point
      r
    }
    if(!is.null(res) && nrow(res)){ cache <<- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk of %d done; adaptive points so far %d/%d\n", nrow(sub), n_adapt(), target))
  }
}

cat(sprintf("adaptive: seed_max=%d, already have %d adaptive points, target %d\n", seed_max, n_adapt(), target))
while(n_adapt() < target){
  d <- with_surr(cache)
  pts <- d[!duplicated(d$point), c("sigma","rate_cv")]
  g_rate <- mgcv::gam(rate_cv ~ s(sigma, k = 8), data = pts)         # sigma -> expected realized rate_cv
  gms <- lapply(metrics, function(mt){ dm <- d[d$metric == mt, ]
    list(st = mgcv::gam(st ~ te(rate_cv, frac_measured, k = 7), data = dm),
         sr = mgcv::gam(sr ~ te(rate_cv, frac_measured, k = 7), data = dm),
         sf = mgcv::gam(sf ~ te(rate_cv, frac_measured, k = 7), data = dm)) })
  n_this <- min(batch, target - n_adapt())
  Nc <- n_this * 25L
  cs <- ifelse(runif(Nc) < 0.12, 0, exp(runif(Nc, log(sigma_lo), log(sigma_hi))))
  cf <- runif(Nc)
  newd <- data.frame(rate_cv = pmax(0, as.numeric(predict(g_rate, data.frame(sigma = cs)))), frac_measured = cf)
  margin <- rep(Inf, Nc)
  for(g in gms){ P <- cbind(predict(g$st, newd), predict(g$sr, newd), predict(g$sf, newd))
    top2 <- apply(P, 1, function(v){ s <- sort(v, decreasing = TRUE); s[1] - s[2] })
    margin <- pmin(margin, top2) }
  n_b <- round(n_this * frac_boundary)
  sel <- c(order(margin)[seq_len(n_b)], sample.int(Nc, n_this - n_b))
  base_id <- max(cache$point)
  design <- data.frame(point = base_id + seq_along(sel), sigma = cs[sel],
                       n_measured = pmax(2L, pmin(n_total, as.integer(round(cf[sel] * n_total)))))
  design$seed <- 800000L + design$point
  run_design(design)
}
cat("done:", adapt_file, "with", length(unique(cache$point)), "points (", n_adapt(), "adaptive )\n")

# Driver for the three-way phase diagram (time-scaled PD vs trait-scaled PD vs direct FD), over the
# grid of evolutionary rate variation (sigma) x trait sampling density (n_measured of n_total). Each
# tool is scored by full-space AUC (see R/simulate_three_way.R); the winner of a replicate is the tool
# with the highest AUC.
#
# RESUMABLE + EXTENSIBLE. One job = one (sigma, n_measured, rep) and produces 3 metric rows. Completed
# jobs are cached to tables/sim_three_way_raw_<tag>.csv and skipped on restart, so an interrupted run
# resumes where it stopped, and re-running with more reps or more sigma values simply fills the gaps.
# Seeds are keyed to a FIXED, append-only master list of sigma values (SIGMA_CANON), so a given
# (sigma, n_measured, rep) is reproducible regardless of the current grid. The per-cell summary is
# always recomputed from the full cache. Usage: Rscript 18b_sim_three_way.R [reps] [ncores] [tag]

library(parallel); library(foreach); library(doParallel); library(dplyr)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
reps   <- if(length(args) >= 1) as.integer(args[1]) else 50
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4
tag    <- if(length(args) >= 3) args[3] else "full"

# APPEND-ONLY master list: never reorder or remove entries, only append new sigma values at the end.
# (Seeds depend on position here; reordering would change cached replicates.)
SIGMA_CANON <- c(0, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5)

# Grid requested for THIS run (any subset/superset of SIGMA_CANON; every value must be in it).
sigma_vec  <- c(0, 0.002, 0.005, 0.01, 0.05, 0.1, 0.2)
n_measured <- c(2, 4, 8)
n_total    <- 8
n_tips     <- 200

stopifnot(all(round(sigma_vec, 8) %in% round(SIGMA_CANON, 8)))
sig_id      <- function(s) match(round(s, 8), round(SIGMA_CANON, 8))
stable_seed <- function(sigma, nm, rep) 100000L + sig_id(sigma) * 10000L + nm * 500L + rep
job_key     <- function(sigma, nm, rep) paste(round(sigma, 8), nm, rep, sep = "|")

raw_file  <- sprintf("tables/sim_three_way_raw_%s.csv", tag)
tmp_file  <- paste0(raw_file, ".tmp")
summ_file <- sprintf("tables/sim_three_way_summary_%s.csv", tag)

# --- load existing cache (resume); fall back to the temp file if a write was interrupted ---
load_cache <- function(){
  f <- if(file.exists(raw_file)) raw_file else if(file.exists(tmp_file)) tmp_file else return(NULL)
  d <- tryCatch(read.csv(f, stringsAsFactors = FALSE), error = function(e) NULL)
  if(is.null(d) || !nrow(d)) return(NULL)
  d$winner <- NULL                                   # recomputed later; keep raw clean
  d[!is.na(d$sigma) & !is.na(d$n_measured) & !is.na(d$rep), ]
}
cache <- load_cache()
done  <- if(is.null(cache)) character(0) else unique(job_key(cache$sigma, cache$n_measured, cache$rep))

# --- requested grid, minus what is already cached ---
grid <- expand.grid(sigma = sigma_vec, n_measured = n_measured, rep = seq_len(reps), KEEP.OUT.ATTRS = FALSE)
grid$k    <- job_key(grid$sigma, grid$n_measured, grid$rep)
grid$seed <- stable_seed(grid$sigma, grid$n_measured, grid$rep)
todo <- grid[!(grid$k %in% done), ]
cat(sprintf("three-way [%s]: %d jobs requested, %d cached, %d to run on %d cores\n",
            tag, nrow(grid), nrow(grid) - nrow(todo), nrow(todo), ncores))

checkpoint <- function(d){                            # crash-safe: write temp, then swap in
  write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file)
  file.rename(tmp_file, raw_file)
}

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
                                  sigma = g$sigma, seed = g$seed), error = function(e) NULL)
      if(!is.null(r)) r$rep <- g$rep
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done (%d jobs); cache now %d rows\n", ci, length(chunks), length(idx), nrow(cache)))
  }
}

# --- per-cell summary from the full cache ---
cache$winner <- c("time","trait","fd")[max.col(cache[, c("auc_time","auc_trait","auc_fd")], ties.method = "first")]
checkpoint(cache)                                     # persist raw with winner column
summ <- cache %>% group_by(metric, sigma, n_measured) %>%
  summarise(n = dplyr::n(),
            frac_time = mean(winner == "time"), frac_trait = mean(winner == "trait"), frac_fd = mean(winner == "fd"),
            adv_trait_over_best_other = mean(auc_trait - pmax(auc_time, auc_fd)), .groups = "drop") %>%
  mutate(modal = c("time","trait","fd")[max.col(cbind(frac_time, frac_trait, frac_fd), ties.method = "first")],
         win_share = pmax(frac_time, frac_trait, frac_fd))
write.csv(summ, summ_file, row.names = FALSE)
cat("wrote", raw_file, "and", summ_file, "\n")
print(as.data.frame(summ[summ$metric == "fric", ]), row.names = FALSE, digits = 3)

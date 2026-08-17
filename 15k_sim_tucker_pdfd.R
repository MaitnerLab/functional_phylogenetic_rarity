# Tucker-style PD-vs-FD convergence with rate heterogeneity and trait-scaled trees (SI). Following
# Tucker, Davies, Cadotte & Pearse (2018, Ecology), across random communities we correlate phylogenetic
# mean pairwise distance with functional MPD, as a function of the number of traits. We extend them by
# (1) adding rate heterogeneity (lognormal relaxed clock, sigma) and (2) using the trait-scaled tree as
# well as the time-scaled one. Grid: sigma x n_traits x replicate trees; means/SE summarised in the
# figure. RESUMABLE: one job = (sigma, n_traits, rep). Usage: Rscript 15k_sim_tucker_pdfd.R [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_tucker_pdfd.R")

args   <- commandArgs(trailingOnly = TRUE)
ncores <- if(length(args) >= 1) as.integer(args[1]) else 4

n_tips <- 200; n_comm <- 500; n_reps <- 20
sigmas   <- c(0, 0.5, 1.0, 2.0)
n_traits_vec <- c(1L, 2L, 4L, 8L, 16L, 32L, 64L, 128L)

raw_file <- "tables/tucker_pdfd_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$sigma, cache$n_traits, cache$rep, sep = "|"))

design <- expand.grid(rep = seq_len(n_reps), n_traits = n_traits_vec, sigma = sigmas, KEEP.OUT.ATTRS = FALSE)
design$seed <- 8000000L + seq_len(nrow(design))
todo <- design[!(paste(design$sigma, design$n_traits, design$rep, sep = "|") %in% done), ]
cat(sprintf("tucker sim: %d sigma x %d n_traits x %d reps = %d requested, %d cached, %d to run on %d cores\n",
            length(sigmas), length(n_traits_vec), n_reps, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_comm"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_tucker_pdfd.R"); g <- sub[j, ]
      r <- tryCatch(tucker_pd_fd_one(n_tips = n_tips, n_traits = g$n_traits, sigma = g$sigma,
                                     n_comm = n_comm, seed = g$seed),
                    error = function(e) NULL)
      if(!is.null(r)) r$rep <- g$rep
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

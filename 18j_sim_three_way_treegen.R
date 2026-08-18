# Supplementary Fig. (tree-model robustness): the continuous three-way phase diagram (rate
# heterogeneity x sampling completeness, per functional metric) repeated for several PHYLOGENY-
# GENERATING models. Every other simulation uses a pure-birth (Yule) tree; here rows = tree model:
# Yule (= main), birth-death (mu/lambda = 0.5), high-turnover birth-death (0.9), and coalescent (rcoal).
# All are rescaled to a common root age, so they differ only in shape (node-depth / branch-length
# distribution). RESUMABLE: one job = (tree_gen, point); checkpoints to tables/sim_three_way_treegen_raw.csv.
# Usage: Rscript 18j_sim_three_way_treegen.R [n_points] [ncores]

library(parallel); library(foreach); library(doParallel)
source("R/simulate_three_way.R")

args   <- commandArgs(trailingOnly = TRUE)
n_pts  <- if(length(args) >= 1) as.integer(args[1]) else 700
ncores <- if(length(args) >= 2) as.integer(args[2]) else 4

n_total <- 32; n_tips <- 200
tree_gens <- c("yule", "birth_death", "high_turnover", "coalescent")

raw_file <- "tables/sim_three_way_treegen_raw.csv"; tmp_file <- paste0(raw_file, ".tmp")
checkpoint <- function(d){ write.csv(d, tmp_file, row.names = FALSE)
  if(file.exists(raw_file)) file.remove(raw_file); file.rename(tmp_file, raw_file) }
cache <- if(file.exists(raw_file)) read.csv(raw_file, stringsAsFactors = FALSE) else
         if(file.exists(tmp_file)) read.csv(tmp_file, stringsAsFactors = FALSE) else NULL
done <- if(is.null(cache)) character(0) else unique(paste(cache$tree_gen, cache$point, sep = "|"))

design <- do.call(rbind, lapply(seq_along(tree_gens), function(ri){
  tg <- tree_gens[ri]; set.seed(70000 + ri)
  is0 <- runif(n_pts) < 0.12
  sigma <- ifelse(is0, 0, exp(runif(n_pts, log(0.02), log(3.0))))
  frac  <- runif(n_pts)
  data.frame(tree_gen = tg, point = seq_len(n_pts), sigma = sigma,
             n_measured = pmax(2L, pmin(n_total, as.integer(round(frac * n_total)))),
             seed = 7000000L + ri * 100000L + seq_len(n_pts), stringsAsFactors = FALSE)
}))
todo <- design[!(paste(design$tree_gen, design$point, sep = "|") %in% done), ]
cat(sprintf("treegen sim: %d tree models x %d points = %d requested, %d cached, %d to run on %d cores\n",
            length(tree_gens), n_pts, nrow(design), nrow(design) - nrow(todo), nrow(todo), ncores))

if(nrow(todo)){
  cl <- makePSOCKcluster(ncores); registerDoParallel(cl); on.exit(stopCluster(cl), add = TRUE)
  `%dopar%` <- foreach::`%dopar%`
  chunks <- split(seq_len(nrow(todo)), ceiling(seq_len(nrow(todo)) / max(ncores * 3L, 12L)))
  for(ci in seq_along(chunks)){ sub <- todo[chunks[[ci]], ]
    res <- foreach(j = seq_len(nrow(sub)), .combine = rbind, .export = c("sub", "n_tips", "n_total"),
                   .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
      source("R/simulate_three_way.R"); g <- sub[j, ]
      r <- tryCatch(three_way_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                  sigma = g$sigma, seed = g$seed, tree_gen = g$tree_gen),
                    error = function(e) NULL)
      if(!is.null(r)){ r$tree_gen <- g$tree_gen; r$point <- g$point }
      r
    }
    if(!is.null(res) && nrow(res)){ cache <- rbind(cache, res); checkpoint(cache) }
    cat(sprintf("  chunk %d/%d done; cache now %d rows\n", ci, length(chunks), nrow(cache)))
  }
}
cat("done:", raw_file, "with", if(is.null(cache)) 0 else nrow(cache), "rows\n")

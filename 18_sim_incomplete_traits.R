# Simulation: does trait-scaling's surrogacy advantage hold under INCOMPLETE trait data and RATE
# VARIATION, when evaluated against the TRUE (full) trait space? See R/simulate_incomplete_traits.R.
#
# Grid: rate heterogeneity sigma x number of measured traits (of n_total). For each replicate the
# trait tree is scaled from the measured subset only, then FRic / occbin / dendrogram-FD surrogacy
# of max-PD(time) and max-PD(trait) is evaluated on BOTH the measured-only and the full trait space.
# Species level (identity cbs), where trait-scaling wins for all metrics on real data too.

library(parallel); library(foreach); library(doParallel)
library(phytools); library(ape); library(traittree); library(Matrix); library(geometry)
source("R/simulate_incomplete_traits.R")

sigma_vec   <- c(0, 0.01, 0.05, 0.1, 0.2)
n_measured  <- c(2, 4, 8)
n_total     <- 8
n_tips      <- 200
reps        <- 10
ncores      <- 2

grid <- expand.grid(sigma = sigma_vec, n_measured = n_measured, rep = seq_len(reps))

cl <- makePSOCKcluster(ncores); registerDoParallel(cl)
`%dopar%` <- foreach::`%dopar%`
raw <- foreach(k = seq_len(nrow(grid)), .combine = rbind,
               .packages = c("phytools","ape","traittree","Matrix","geometry")) %dopar% {
  source("R/simulate_incomplete_traits.R")
  g <- grid[k, ]
  r <- tryCatch(incomplete_surrogacy_one(n_tips = n_tips, n_total = n_total, n_measured = g$n_measured,
                                         sigma = g$sigma, pca_axes = 4,
                                         seed = 7000 + 100 * which(sigma_vec == g$sigma) + 10 * g$n_measured + g$rep),
                error = function(e) NULL)
  if(!is.null(r)) r$rep <- g$rep
  r
}
stopCluster(cl)

write.csv(raw, "tables/sim_incomplete_traits_raw.csv", row.names = FALSE)

# summary: mean surrogacy time/trait and trait-minus-time per metric x eval x sigma x n_measured
agg <- aggregate(cbind(time, trait) ~ metric + eval + sigma + n_measured, data = raw, FUN = mean)
agg$trait_minus_time <- agg$trait - agg$time
agg$pct_trait_win <- aggregate((trait > time) ~ metric + eval + sigma + n_measured, data = raw,
                               FUN = function(x) mean(x) * 100)[, 5]
agg <- agg[order(agg$metric, agg$eval, agg$sigma, agg$n_measured), ]
write.csv(agg, "tables/sim_incomplete_traits_summary.csv", row.names = FALSE)
print(agg, row.names = FALSE, digits = 3)

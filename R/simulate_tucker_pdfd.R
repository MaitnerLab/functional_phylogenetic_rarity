# Tucker-style PD-vs-FD convergence, extended with rate heterogeneity and trait-scaled trees.
#
# Tucker, Davies, Cadotte & Pearse (2018, Ecology 99:1473-1479) showed that, across communities, the
# correlation between phylogenetic diversity and functional (trait) diversity STRENGTHENS as more
# traits enter the FD measure, so a time-scaled phylogeny becomes a better FD surrogate with more
# traits. They evolved traits under Brownian motion on the TIME-scaled tree only. Here we (1) add rate
# heterogeneity (our lognormal relaxed clock) and (2) compare the TIME-scaled tree with the TRAIT-
# scaled tree. Prediction: time-scaled PD converges on FD only under near-clock evolution; under rate
# heterogeneity its convergence stalls below 1, whereas trait-scaled PD keeps converging on FD.
#
# Metric (Tucker-style): for random communities we correlate phylogenetic mean pairwise distance (MPD,
# cophenetic) with functional MPD (mean pairwise Euclidean distance in standardized trait space),
# across communities, separately for the time-scaled and trait-scaled trees, as a function of n_traits.

source("R/simulate_incomplete_traits.R")   # simulate_incomplete_one (+ tree_gen / rate models)

tucker_pd_fd_one <- function(n_tips = 200, n_traits = 8, sigma = 0.5, n_comm = 300,
                             comm_min = 10, comm_max = 100, seed = NULL, tree_gen = "yule"){
  sim <- simulate_incomplete_one(n_tips = n_tips, n_total = n_traits, n_measured = n_traits,
                                 sigma = sigma, seed = seed, tree_gen = tree_gen)
  sp <- rownames(sim$traits_full)
  Dfunc  <- as.matrix(stats::dist(scale(sim$traits_full)))      # functional (trait) distances
  Dtime  <- stats::cophenetic(sim$time_tree)[sp, sp]            # phylogenetic distances, time-scaled
  Dtrait <- stats::cophenetic(sim$trait_tree)[sp, sp]           # phylogenetic distances, trait-scaled
  if(!is.null(seed)) set.seed(seed + 99991L)
  mpd <- function(D, idx){ s <- D[idx, idx]; mean(s[upper.tri(s)]) }
  res <- vapply(seq_len(n_comm), function(i){
    idx <- sample.int(n_tips, sample(comm_min:comm_max, 1))
    c(f = mpd(Dfunc, idx), t = mpd(Dtime, idx), r = mpd(Dtrait, idx))
  }, numeric(3))
  data.frame(n_traits = n_traits, sigma = sigma, rate_cv = sim$rate_cv, tree_gen = tree_gen,
             cor_time_fd  = cor(res["t", ], res["f", ]),
             cor_trait_fd = cor(res["r", ], res["f", ]))
}

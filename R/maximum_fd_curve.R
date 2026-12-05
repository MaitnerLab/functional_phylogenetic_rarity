# Modified from Mazel et al 2018
source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")
source("R/GreedyFD_v2.R")
source("R/robust_convhulln.R")

#' Maximum functional diversity (FD) accumulation curve
#'
#' GreedyFD is a penalized heuristic, not an exact optimizer, so a single run with a
#' single penalty pair does NOT recover the maximum achievable FD. Following Mazel et al.
#' (2018; see the FD_PD_Max README), we run GreedyFD across many penalty parameter pairs
#' and keep, at each richness level, the MAXIMUM convex-hull volume obtained across all
#' pairs (the upper envelope). This is the ceiling that surrogacy is measured against, so
#' under-powering it makes trait-scaled PD appear to exceed the maximum FD (surrogacy > 1).
#'
#' @param traits trait matrix. Rownames should be species, colnames traits
#' @param n_penalty Number of (PenalK, PenalY) pairs to draw and take the envelope over.
#'   Mazel et al. use 1000; larger is a tighter (higher) ceiling at greater compute cost.
#' @param penalty_mean,penalty_sd Mean/SD of the normal distribution the penalty pairs are
#'   drawn from (Mazel et al. use mean = 1, sd = 0.5).
#' @param penalty_params Optional n x 2 matrix of (PenalK, PenalY) pairs to use directly.
#'   If supplied, n_penalty/penalty_mean/penalty_sd/seed are ignored.
#' @param seed Optional seed for drawing the penalty pairs (for reproducibility).
#' @param output_dir,base_file_name Where to write the resulting curve (parquet). If
#'   base_file_name is NULL, nothing is written.
#' @param pct_iter Percentages of species at which to evaluate the curve.
maximum_fd_curve <- function(traits,
                             n_penalty = 1000,
                             penalty_mean = 1,
                             penalty_sd = 0.5,
                             penalty_params = NULL,
                             seed = NULL,
                             output_dir,
                             base_file_name,
                             pct_iter = seq(10,100,10)){

  n_species <- round((pct_iter * .01) * nrow(traits))

  # Precompute the species x species distance matrix ONCE and reuse it for every
  # GreedyFD call (otherwise dist() is recomputed n_penalty x length(pct_iter) times).

  D <- as.matrix(dist(traits))

  # Build the set of penalty parameter pairs to explore

  if(is.null(penalty_params)){

    if(!is.null(seed)){ set.seed(seed) }

    # byrow = TRUE so the pairs are drawn one (PenalK, PenalY) at a time: with a fixed
    # seed, a larger n_penalty is then a SUPERSET of a smaller one (the first m pairs are
    # identical). This makes the envelope monotonically non-decreasing in n_penalty, so an
    # n_penalty tuning sweep (see tune_n_penalty.R) plateaus cleanly.
    penalty_params <- matrix(data = rnorm(n = 2 * n_penalty,
                                          mean = penalty_mean,
                                          sd = penalty_sd),
                             nrow = n_penalty,
                             ncol = 2,
                             byrow = TRUE)
  }

  n_penalty <- nrow(penalty_params)

  # Upper envelope of FD across all penalty pairs, evaluated at each richness level

  envelope <- rep(-Inf, length(n_species))

  for(p in 1:n_penalty){

    PenalK <- penalty_params[p, 1]
    PenalY <- penalty_params[p, 2]

    curve_p <- rep(NA_real_, length(n_species))
    greedy_fd_out <- NULL

    for(f in seq_along(n_species)){

      spp_to_sample <- n_species[f]

      #select species (accumulating: reuse the previous, smaller selection as the seed)

      if(spp_to_sample >= nrow(traits)){

        greedy_fd_out <- rownames(traits)

      }else{

        greedy_fd_out <- GreedyFD_v2(Traits = traits,
                                     k = spp_to_sample,
                                     starting_species = greedy_fd_out,
                                     penal = TRUE,
                                     deter = TRUE,
                                     PenalK = PenalK,
                                     PenalY = PenalY,
                                     D = D)

      }

      curve_p[f] <- robust_convhulln(matrix = traits[greedy_fd_out, ])

    } #End richness loop

    envelope <- pmax(envelope, curve_p, na.rm = TRUE)

  } #End penalty loop

  # Any richness level with no valid hull across all pairs becomes NA rather than -Inf

  envelope[is.infinite(envelope)] <- NA_real_

  max_fd <- data.frame(n_species = n_species,
                       FD = envelope)

  # Write output

  if(!is.null(base_file_name)){
    # (re)create the folder here: the curve can take hours, and an empty folder can disappear
    # in the meantime (git removes empty folders when deletions inside them are staged)
    if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(x = max_fd,
                         sink = file.path(output_dir,
                                          paste(base_file_name,".gz.parquet",
                                                sep = ""))
    )
  }

  return(max_fd)

}

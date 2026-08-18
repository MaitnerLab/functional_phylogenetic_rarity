library(phytools)
library(dplyr)
library(funrar)
library(traittree)
#' @param sigma Adds variation to branch evolutionary rates by treating evolutionary rate as a trait that is simulated with ancestral state 0 and sigma.
source("superseded/simulate_correlations.R")
simulate_correlation_gradient <- function(max_measured = 10,
                                  n_trees = 10,
                                  n_tips = 100,
                                  n_years = 1000,
                                  seed = 2005,
                                  sigma_vector = c(0, .0001, .001, .01, .1)){

  out_raw <- NULL
  out_cor <- NULL

  set.seed(seed)

  for(i in 1:length(sigma_vector)){

    sigma_i <- sigma_vector[i]

    message("Starting sigma ", i," of ",length(sigma_vector)," : ",sigma_i)

    out_i <-
    simulate_correlations(max_measured = max_measured,
                          n_trees = n_trees,
                          n_tips = n_tips,
                          n_years = n_years,
                          seed = seed,
                          sigma = sigma_i)

    out_cor <- bind_rows(out_cor,out_i$correlations)
    out_raw <- bind_rows(out_raw,out_i$raw)

    rm(out_i,sigma_i)


  }#i loop

  sampling_md <- data.frame(max_measured = max_measured,
                            n_trees = n_trees,
                            n_tips = n_tips,
                            n_years = n_years,
                            seed = seed)

  output <- list(out_cor = out_cor,
                 out_raw = out_raw,
                 sampling_md = sampling_md)

  return(output)
}#end fx

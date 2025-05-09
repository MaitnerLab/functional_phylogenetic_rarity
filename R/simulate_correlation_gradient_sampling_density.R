library(phytools)
library(dplyr)
library(funrar)
library(traittree)
#' @param sigma Adds variation to branch evolutionary rates by treating evolutionary rate as a trait that is simulated with ancestral state 0 and sigma.
#' @param coverage_vector numeric (1 to 100). Vector of percentages to sample (Across all traits and species)
#' @param max_attempts integer.  Maximum number of attempts to try fitting a phyolpars model.
source("R/simulate_correlations_varying_trait_coverage.R")
simulate_correlation_gradient_sampling_density <- function(n_traits_measured = 20,
                                                           n_trees = 10,
                                                           n_tips = 1000,
                                                           n_years = 1000,
                                                           seed = 2005,
                                                           sigma_vector = c(0, .0001, .001, .01, .1),
                                                           coverage_vector = seq(from = 10,to=100,by=10),
                                                           max_attempts = 20){

  out_raw <- NULL
  out_cor <- NULL

  set.seed(seed)

  # check inputs to keep myself from being dumb

    if(any(coverage_vector > 100 | coverage_vector < 1)){

      stop("Coverage should be in percent (i.e., between 1 and 100")

    }

  for(i in 1:length(sigma_vector)){

    sigma_i <- sigma_vector[i]

    message("Starting sigma ", i," of ",length(sigma_vector)," : ",sigma_i)

    #note: the while loop here is to handle rare bugs that pop up in phylopars, seem related to the c++ code in it

    attempts <- 1

    out_i <- NA
    class(out_i) <- "error"

    while(inherits(out_i,"error")){

      message("Attempt ",attempts," out of ",max_attempts)

      if(attempts > max_attempts){stop("Error keeps popping up")}

      out_i <-
        tryCatch(simulate_correlations_varying_trait_coverage(n_traits_measured = n_traits_measured,
                                                              n_trees = n_trees,
                                                              n_tips = n_tips,
                                                              n_years = n_years,
                                                              seed = seed,
                                                              sigma = sigma_i,
                                                              coverage_vector = coverage_vector),
                 error = function(e){e})

      attempts <- attempts+1

    }

    out_cor <- bind_rows(out_cor,out_i$correlations)
    out_raw <- bind_rows(out_raw,out_i$raw)

    rm(out_i,sigma_i)


  }#i loop

  output <- list(out_cor = out_cor,
                 out_raw = out_raw)

  return(output)
}#end fx

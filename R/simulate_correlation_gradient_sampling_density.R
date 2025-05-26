library(phytools)
library(dplyr)
library(funrar)
library(traittree)
#' @param sigma Adds variation to branch evolutionary rates by treating evolutionary rate as a trait that is simulated with ancestral state 0 and sigma.
#' @param coverage_vector numeric (1 to 100). Vector of percentages to sample (Across all traits and species)
#' @param max_attempts integer.  Maximum number of attempts to try fitting a phyolpars model.
#' @param n_traits_total Total number of traits to simulate
source("R/simulate_correlations_varying_trait_coverage.R")
simulate_correlation_gradient_sampling_density <- function(n_traits_total = 20,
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

  # Generate trees

    trees <- list()

    for(i in 1:n_trees){

      tree_i <- pbtree(n = n_tips)

      #rescale the tree so the total amount of time represented is n_years

      tree_i$edge.length <- tree_i$edge.length*(n_years/mean(diag(vcv.phylo(tree_i))))

      trees[[i]] <- tree_i

      rm(tree_i)

    }


  # iterate over trees

      for(i in 1:n_trees){

        message("Starting tree ", i," of ",n_trees)

        tree_i <- trees[[i]]

        #iterate over sigmas

        for(s in 1:length(sigma_vector)){

          set.seed(seed)

            message("Starting sigma ", s," of ",length(sigma_vector)," : ",sigma_vector[s])

          # get rate heterogeneity


          node_rates_i <- rTraitCont(phy = tree_i,
                                     model = "BM",
                                     sigma = sigma_vector[s],
                                     root.value = .1,
                                     ancestor = TRUE)

          edges_i <- tree_i$edge

          rates_i <- apply(X = edges_i,
                           MARGIN = 1,
                           FUN = function(x){

                             mean(node_rates_i[x[1]],node_rates_i[x[2]])

                           })

          rm(edges_i,node_rates_i)

          # make measured traits

          traits_complete <- NULL

          for(j in 1:n_traits_total){

            trait_j <- rTraitCont(phy = tree_i,
                                  model = "BM",
                                  sigma = rates_i)

            traits_complete <- cbind(traits_complete,trait_j)

          }


          traits_complete <- as.data.frame(traits_complete)
          colnames(traits_complete) <- paste("m",1:n_traits_total,sep = "")
          species <- as.character(tree_i$tip.label)
          rownames(traits_complete) <- species
          rm(trait_j,j,species)

          # code here

          out_is <- NA
          class(out_is) <- "error"
          attempts <- 1

          # This while loop is here to deal with a persistent bug in phylopars

          while(inherits(out_is,"error")){

            if(attempts > max_attempts){

              message("Reached max attempts")
              break}


            out_is <- tryCatch(simulate_correlations_varying_trait_coverage(coverage_vector = coverage_vector,
                                                                   tree = tree_i,
                                                                   traits_complete = traits_complete,
                                                                   seed = seed+attempts),
                               error=function(e){e})

            if(inherits(out_is,"error")){message("Issue with phylopars, re-trying.\nAttempt ",
                                                 attempts," of ",max_attempts,
                                                 "\nError Message: ",out_is)}

            attempts <- attempts+1


          }

          if(inherits(out_is,"error")){

            message("Issue with phylopars, logging NAs for this replicate")

            out_is$correlations <-
              data.frame(var1 = NA,
                         var2 = NA,
                         value = NA,
                         trait_coverage_pct = NA)

            out_is$raw <- data.frame(fu_all = NA,
                                     fu_sampled = NA,
                                     fd_all = NA,
                                     fd_sampled = NA,
                                     ed_time = NA,
                                     ed_trait = NA,
                                     mpd_time = NA,
                                     mpd_trait = NA,
                                     trait_coverage_pct = NA)
            }


          out_is$correlations$sigma <- sigma_vector[s]
          out_is$correlations$tree <- i
          out_is$raw$sigma <- sigma_vector[s]
          out_is$raw$tree <- i
          rownames(out_is$raw) <- NULL

          out_cor <- bind_rows(out_cor,out_is$correlations)
          out_raw <- bind_rows(out_raw,out_is$raw)

        }# s loop

      }# i loop


  output <- list(out_cor = out_cor,
                 out_raw = out_raw)

  return(output)

}#end fx

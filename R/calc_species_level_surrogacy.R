#' @param traits


library(FD)
library(parallel)
library(foreach)
library(doParallel)
library(ape)


#####################
#'@param n_random_fd not implemented yet
#'@param n_max_pd_fd not implemented yet
#'@param trait_dir directory containing sets of traits
#'@param time_trees multiphylo containing multiple phylogenies
#'@param trait_tree_dir directory containing trait-calibrated phylogenies
#'@param output_base_dir directory to containg output
#'@param ncores number of cores to use
#'@param pct_iter vector of percentages to use for optimizations (c(10,20) means conserving 10 percent of species, 20 percent of species, etc.)
#'@param n_penalty number of (PenalK, PenalY) penalty pairs used to build the maximum-FD envelope (Mazel et al. use 1000). The maximum-FD curve is the upper envelope of convex-hull volume across these pairs; too few pairs under-estimates the FD ceiling and can make trait-scaled PD appear to exceed it (surrogacy > 1).
#'@param n_reps Optional cap on the number of replicates (trait/phylogeny pairs) to process, taken as the numerically-first n_reps iterations. NULL (default) processes every replicate in trait_dir. Use a small value (e.g. 3) to time and sanity-check a run before committing to the full set. NOTE: the AUC/surrogacy step reads whatever curve files are on disk, so for a clean small test point output_base_dir at an empty directory.
#'@param pca_variance If not NULL, reduce the traits to their leading principal axes (retaining this fraction of variance, via reduce_traits_pca) BEFORE computing the FD convex hull and the greedy FD selection. Use for high-dimensional (unique) trait sets, where convex-hull FRic is intractable/unstable; leave NULL for low-dimensional (shared) sets. Only the functional-diversity computation is reduced - the phylogeny stays raw-trait, so this is outside the Uyeda et al. (2015) critique of PC axes in evolutionary models. n_penalty must be tuned in the same (reduced) space it will be used in.
calc_species_level_surrogacy <- function(n_random_fd = 100,
                                         n_max_pd_fd = 100,
                                         trait_dir = "trait_data/output/unique_traits/mammals/",
                                         time_trees = "phylogenies/mammal_trees.rds",
                                         trait_tree_dir = "phylogenies/output/unique_traits/mammals/",
                                         output_base_dir = "surrogacy/mammals/unique/",
                                         ncores = 2,
                                         pct_iter = c(10,20,30,40,50,60,70,80,90,100),
                                         n_penalty = 1000,
                                         n_reps = NULL,
                                         pca_variance = NULL,
                                         overwrite=FALSE){

  cl <- makePSOCKcluster(ncores)
  #cl <- makePSOCKcluster( detectCores()-1 )
  registerDoParallel(cl)

  # Ensure the cluster is always shut down, even if the function errors partway through

  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)

  # Load needed fxs

  source("R/random_fd_curve.R")
  source("R/robust_convhulln.R")
  source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")


  # load files

    trait_files <- list.files(trait_dir,pattern = ".rds",full.names = TRUE)
    trait_trees <- list.files(trait_tree_dir,pattern = ".tre",full.names = TRUE)
    time_trees <- readRDS(time_trees)

  # Optionally restrict to the first n_reps replicates (for quick testing). All four
  # curve loops iterate over trait_files and key the time/trait trees by the iteration
  # number parsed from each filename, so subsetting trait_files alone limits every loop.

    if(!is.null(n_reps)){
      trait_files <- trait_files[order(readr::parse_number(basename(trait_files)))]
      trait_files <- utils::head(trait_files, n_reps)
      message("n_reps set: processing ", length(trait_files), " replicate(s): iterations ",
              paste(readr::parse_number(basename(trait_files)), collapse = ", "))
    }

  #1, calculate FD accumulation using random draws

      # Check for dir

        if(!dir.exists(file.path(output_base_dir))){
          dir.create(file.path(output_base_dir),recursive = TRUE)
        }

        if(!dir.exists(file.path(output_base_dir,"random_fd"))){
          dir.create(file.path(output_base_dir,"random_fd"))
        }

      random_fd_curves_status  <- foreach(i=1:length(trait_files),
                                   .combine = rbind) %dopar% {

        source("R/random_fd_curve.R")
        source("R/robust_convhulln.R")

        #source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")


        # Load traits i

          traits_i <- readRDS(trait_files[i])

        # reduce trait space for the FD/hull computation (unique traits) if requested
          if(!is.null(pca_variance)){
            source("R/reduce_traits_pca.R")
            traits_i <- reduce_traits_pca(traits_i, variance_retained = pca_variance)
          }

        #Get iteration number

          i <- readr::parse_number(basename(trait_files[i]))


        # Check for existing file

          if(file.exists(file.path(output_base_dir,"random_fd",
                                   paste("random_fd",i,".gz.parquet",sep = ""))) &
             !overwrite ){return(invisible(NULL))}

        # Calc surrogacy

        random_fd_curve(traits_i,
                         output_dir = file.path(output_base_dir,"random_fd"),
                         base_file_name = paste("random_fd",i,sep = ""),
                         pct_iter = pct_iter)

        return(invisible(NULL))

      }

  #2, calculate FD maximum accumulation
  #   The maximum-FD curve is the upper envelope of GreedyFD across n_penalty penalty
  #   pairs (drawn following Mazel et al. 2018: normal, mean = 1, sd = 0.5), handled
  #   inside maximum_fd_curve(). A per-replicate seed keeps the draws reproducible.

  # Check for dir

  if(!dir.exists(file.path(output_base_dir,"max_fd"))){
    dir.create(file.path(output_base_dir,"max_fd"))
  }


  max_fd_curves  <- foreach( i = 1:length(trait_files),
                             .combine = rbind) %dopar% {

    source("R/maximum_fd_curve.R")

      # Load traits i

        traits_i <- readRDS(trait_files[i])

      # reduce trait space for the FD/hull computation (unique traits) if requested
        if(!is.null(pca_variance)){
          source("R/reduce_traits_pca.R")
          traits_i <- reduce_traits_pca(traits_i, variance_retained = pca_variance)
        }

      #Get iteration number

        i <- readr::parse_number(basename(trait_files[i]))

      # Check for existing file

        if(file.exists(file.path(output_base_dir,"max_fd",
                                 paste("max_fd",i,".gz.parquet",sep = ""))) &
           !overwrite ){return(invisible(NULL))}

      # Calc surrogacy

    maximum_fd_curve(traits = traits_i,
                     n_penalty = n_penalty,
                     seed = 2005 + i,
                     output_dir = file.path(output_base_dir,"max_fd"),
                     base_file_name = paste("max_fd",i,sep = ""),
                     pct_iter = pct_iter)

    return(invisible(NULL))


  } #end max fd fx

  #3, calculate PDtime max

  source("R/maximum_pd_curve.R")

  # Check for dir

  if(!dir.exists(file.path(output_base_dir,"max_pd_time"))){
    dir.create(file.path(output_base_dir,"max_pd_time"))
  }


  max_pd_time_curves  <- foreach( i = 1:length(trait_files),
                                  .combine = rbind,
                                  .packages = "ape") %dopar% {

    source("R/maximum_pd_curve.R")

    # Load traits i

      traits_i <- readRDS(trait_files[i])

    # reduce trait space for the FD/hull computation (unique traits) if requested
      if(!is.null(pca_variance)){
        source("R/reduce_traits_pca.R")
        traits_i <- reduce_traits_pca(traits_i, variance_retained = pca_variance)
      }

    #Get iteration number

      i <- readr::parse_number(basename(trait_files[i]))

    # Load time tree i

      time_phy_i <- time_trees[[i]]

    # Check for existing file

      if(file.exists(file.path(output_base_dir,"max_pd_time",
                               paste("max_pd_time",i,".gz.parquet",sep = ""))) &
         !overwrite ){return(invisible(NULL))}

    # Calc surrogacy

    maximum_pd_curve(tree = time_phy_i,
                     traits = traits_i,
                     output_dir = file.path(output_base_dir,"max_pd_time"),
                     base_file_name = paste("max_pd_time",i,sep = ""),
                     pct_iter = pct_iter)

    return(invisible(NULL))

  }

  #4 calculate PDtraits max

  # Check for dir

  if(!dir.exists(file.path(output_base_dir,"max_pd_trait"))){
    dir.create(file.path(output_base_dir,"max_pd_trait"))
  }


  max_pd_trait_curves  <- foreach( i = 1:length(trait_files),
                                   .combine = rbind,
                                   .packages = c("ape","tidyverse")) %dopar% {

    source("R/maximum_pd_curve.R")


    # Load traits i

      traits_i <- readRDS(trait_files[i])

    # reduce trait space for the FD/hull computation (unique traits) if requested
      if(!is.null(pca_variance)){
        source("R/reduce_traits_pca.R")
        traits_i <- reduce_traits_pca(traits_i, variance_retained = pca_variance)
      }

    #Get iteration number

      i <- readr::parse_number(basename(trait_files[i]))

    # Load time tree i

      trait_phy_i <-
        trait_trees[i] %>%
        strsplit(split = "[0-9]+")%>%
        unlist() %>%
        paste(collapse = as.character(i))


    # Get trait phy iteration number

      i_trait <- readr::parse_number(basename(trait_phy_i))

      if(i_trait != i){stop("Iteration mismatch between traits and trait trees")}

      trait_phy_i <- read.tree(trait_phy_i)

    # Check for existing file

      if(file.exists(file.path(output_base_dir,"max_pd_trait",
                               paste("max_pd_trait",i,".gz.parquet",sep = ""))) &
         !overwrite ){return(invisible(NULL))}

    # Calc surrogacy

      maximum_pd_curve(tree = trait_phy_i,
                       traits = traits_i,
                       output_dir = file.path(output_base_dir,"max_pd_trait"),
                       base_file_name = paste("max_pd_trait",i,sep = ""),
                       pct_iter = pct_iter)

      return(invisible(NULL))

  }


  source("R/get_aucs.R")

  #5 calculate AUCs

  #a) random FD

  random_fd_curves <- list.files(file.path(output_base_dir,"random_fd"),
                                 pattern = "random_fd",
                                 full.names = TRUE)

  random_fd_aucs <- get_aucs(parquet_filenames = random_fd_curves)

  #b) max FD

  max_fd_curves <- list.files(file.path(output_base_dir,"max_fd"),
                                 pattern = "max_fd",
                                 full.names = TRUE)

  max_fd_aucs <- get_aucs(parquet_filenames = max_fd_curves)


  #c) max PD time

  max_pd_time_curves <- list.files(file.path(output_base_dir,"max_pd_time"),
                              pattern = "max_pd_time",
                              full.names = TRUE)

  max_pd_time_aucs <- get_aucs(parquet_filenames = max_pd_time_curves)



  #d) max PD traits

  max_pd_trait_curves <- list.files(file.path(output_base_dir,"max_pd_trait"),
                                   pattern = "max_pd_trait",
                                   full.names = TRUE)

  max_pd_trait_aucs <- get_aucs(parquet_filenames = max_pd_trait_curves)


  #6 Calculate surrogacy

  # Combine the AUCs into one row per replicate (iteration), keeping just the AUC of
  # each of the four curves.

  all_aucs <-
    random_fd_aucs    |> dplyr::select(iteration, random_fd_AUC    = AUC) |>
    dplyr::left_join(max_fd_aucs       |> dplyr::select(iteration, max_fd_AUC       = AUC), by = "iteration") |>
    dplyr::left_join(max_pd_time_aucs  |> dplyr::select(iteration, max_pd_time_AUC  = AUC), by = "iteration") |>
    dplyr::left_join(max_pd_trait_aucs |> dplyr::select(iteration, max_pd_trait_AUC = AUC), by = "iteration")

  # Surrogacy per replicate, following Mazel et al. 2018:
  #    1  = maximizing PD captures FD as well as directly maximizing FD (the ceiling)
  #    0  = no better than a random set of the same number of species (the floor)
  #   <0  = worse than random
  #   >1  = beats the FD-maximizing heuristic; should be rare now that max_fd is the
  #         upper envelope across many penalty pairs (see maximum_fd_curve()). Persistent
  #         values > 1 suggest n_penalty is too low.

  surrogacy_scores <-
    all_aucs |>
    dplyr::mutate(
      surrogacy_time_for_fd  = (max_pd_time_AUC  - random_fd_AUC) / (max_fd_AUC - random_fd_AUC),
      surrogacy_trait_for_fd = (max_pd_trait_AUC - random_fd_AUC) / (max_fd_AUC - random_fd_AUC)
    )

  # Summarise across replicates (na.rm guards against any replicate whose curves are
  # missing, e.g. only partially regenerated on disk).

  st <- surrogacy_scores$surrogacy_time_for_fd
  sr <- surrogacy_scores$surrogacy_trait_for_fd

  surrogacy_summary <-
    data.frame(
      n_replicates           = nrow(surrogacy_scores),
      mean_surrogacy_time    = mean(st,   na.rm = TRUE),
      mean_surrogacy_trait   = mean(sr,   na.rm = TRUE),
      median_surrogacy_time  = median(st, na.rm = TRUE),
      median_surrogacy_trait = median(sr, na.rm = TRUE),
      sd_surrogacy_time      = sd(st,     na.rm = TRUE),
      sd_surrogacy_trait     = sd(sr,     na.rm = TRUE),
      max_surrogacy_time     = max(st,    na.rm = TRUE),
      max_surrogacy_trait    = max(sr,    na.rm = TRUE),
      # % of replicates where trait-scaled PD is the better FD surrogate
      pct_trait_better_than_time = mean(sr > st, na.rm = TRUE) * 100,
      # % of replicates where PD "beats" the FD maximizer (surrogacy > 1)
      pct_trait_over_maxfd   = mean(sr > 1, na.rm = TRUE) * 100,
      pct_time_over_maxfd    = mean(st > 1, na.rm = TRUE) * 100
    )

  #7 return (cluster is stopped via on.exit)

  return(list(
    aucs             = all_aucs,
    surrogacy_scores = surrogacy_scores,
    summary          = surrogacy_summary
  ))


}


#########################################







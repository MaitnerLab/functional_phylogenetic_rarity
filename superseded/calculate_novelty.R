#inputs:
  # trait-scaled phylos ()
  # time-scaled phylos ()
  # traits (functional uniqueness)

library(ape)
library(caper)
library(funrar)
library(tidyverse)

calculate_novelty <- function(time_multiphylo,
                              trait_phylo_folder,
                              trait_folder,
                              occurrence_folder,
                              output_parquet_folder,
                              output_file_basename,
                              min_coverage = 0.01,
                              overwrite=FALSE){

  # create output folders if needed

    if(!dir.exists(output_parquet_folder)){
      dir.create(output_parquet_folder,recursive = TRUE)}

  # Get md from phylos

    phylos <- list.files(trait_phylo_folder,
                         pattern = ".tre",
                         full.names = TRUE)

    spp_in_phylo <- read.tree(phylos[1])$tip.label


  # get md from traits

    traits <- list.files(trait_folder,
                         pattern = ".rds",
                         full.names = TRUE)

    # Get md from occurrences

    occ_data <- open_dataset(occurrence_folder)

    occ_spp <- occ_data %>%
      filter(layer >= min_coverage)%>%
      dplyr::select(species) %>%
      unique() %>%
      mutate(species = gsub(pattern = " ",replacement = "_",x = species))%>%
      filter(species %in% spp_in_phylo)%>%
      collect() %>%
      pull(species)




  for( i in 1:length(phylos)){

    message("Processing phy/traits ",i, " of ",length(phylos))

    # skip if done

    if(!overwrite){

      if(file.exists( file.path(output_parquet_folder,
                                paste(output_file_basename,
                                      readr::parse_number(
                                        tools::file_path_sans_ext(basename(phylos[i]))),
                                      ".gz.parquet",sep = "")))){

        message("phy/traits ",i, " of ",length(phylos)," already done, skipping")

        next
      }



    }

    phy_i <- read.tree(phylos[i])

    traits_i <- readRDS(traits[i])

    time_phy_i <- time_multiphylo[[readr::parse_number(tools::file_path_sans_ext(basename(phylos[i])))]]


    if(tools::file_path_sans_ext(basename(phylos[i])) !=
       tools::file_path_sans_ext(basename(traits[i])) ){

      stop("filename mismatch")

    }


    # prune tree to only include species with spatial data

    phy_i <- drop.tip(phy = phy_i,
                      tip = base::setdiff(x = phy_i$tip.label,
                                          y = occ_spp))

    time_phy_i <- drop.tip(phy = time_phy_i,
                           tip = base::setdiff(x = time_phy_i$tip.label,
                                               y = occ_spp))

    # prune traits to only include species with spatial data

    traits_i <- traits_i[which(rownames(traits_i) %in% occ_spp),]

    # generate output info

    out_i <- data.frame(species = phy_i$tip.label,
                        ed_trait = NA,
                        ed_time = NA,
                        mpd_trait = NA,
                        mpd_time = NA,
                        nnd_trait = NA,
                        nnd_time = NA,
                        fu = NA,
                        fd = NA)

    # ED stuff
      # note:using caper because it was 20x faster in time trials than picante and they gave identical results


    ed_trait <- caper::ed.calc(cm = phy_i,
                                     polytomy.cf = "none")

    ed_time <- caper::ed.calc(cm = time_phy_i,
                               polytomy.cf = "none")

    ed_trait <- ed_trait$spp
    ed_time <- ed_time$spp

    # reorder ed to match output file

    rownames(ed_trait) <- NULL
    rownames(ed_time) <- NULL

    ed_trait <- ed_trait %>%
      column_to_rownames(var="species")

    ed_time <- ed_time %>%
      column_to_rownames(var="species")


    ed_trait <- ed_trait[out_i$species,,drop=FALSE]
    ed_time <- ed_time[out_i$species,,drop=FALSE]

    if(!all(rownames(ed_trait)==out_i$species)){
      stop("ordering mismatch with ED")
    }

    if(!all(rownames(ed_time)==out_i$species)){
      stop("ordering mismatch with ED")
    }


    out_i$ed_trait <- ed_trait$ED


    out_i$ed_time <- ed_time$ED



    # FD stuff

    # trait matrix species = rows, traits = columns
    # comm matrix, sites = rows, species = columns

      # get species x species distance matrix (needed by funrar)

    trait_dist <- compute_dist_matrix(traits_table = traits_i,
                        metric = "euclidean",
                        center = FALSE,
                        scale=FALSE)

    fu <- uniqueness_tidy(dist_matrix = trait_dist,
                          com_df = out_i %>%
                            dplyr::select(species),
                          sp_col = "species")

    fd <- distinctiveness_global(dist_obj = trait_dist)


    # reorder outputs as needed

    fu <- fu %>%
      column_to_rownames(var="species")

    fd <- fd %>%
      column_to_rownames(var="species")


    fu <- fu[out_i$species,,drop=FALSE]
    fd <- fd[out_i$species,,drop=FALSE]

    if(!all(rownames(fu)==out_i$species)){
      stop("ordering mismatch with FunUniq")
    }

    if(!all(rownames(fd)==out_i$species)){
      stop("ordering mismatch with FunDist")
    }

    out_i$fu <- fu$Ui

    out_i$fd <- fd$global_di

    # MPD and NND

    # get mpd

    trait_tree_dist_i <- cophenetic.phylo(phy_i)
    time_tree_dist_i <- cophenetic.phylo(time_phy_i)

    trait_mpd <- apply(X = trait_tree_dist_i,
                       MARGIN = 1,
                       FUN = function(x){mean(x[x!=0])})

    time_mpd <- apply(X = time_tree_dist_i,
                      MARGIN = 1,
                      FUN = function(x){mean(x[x!=0])})

    # get NND

    trait_nnd <- apply(X = trait_tree_dist_i,
                       MARGIN = 1,
                       FUN = function(x){min(x[x!=0])})

    time_nnd <- apply(X = time_tree_dist_i,
                      MARGIN = 1,
                      FUN = function(x){min(x[x!=0])})

    time_nnd <- time_nnd[out_i$species,drop=FALSE]
    time_mpd <- time_mpd[out_i$species,drop=FALSE]


    # check the ordering


    if(!all(names(trait_nnd)==out_i$species)){
      stop("ordering mismatch with trait NND")
    }

    if(!all(names(trait_mpd)==out_i$species)){
      stop("ordering mismatch with trait MPD")
    }

    if(!all(names(time_nnd)==out_i$species)){
      stop("ordering mismatch with time NND")
    }

    if(!all(names(time_mpd)==out_i$species)){
      stop("ordering mismatch with time MPD")
    }


    out_i$mpd_trait <- trait_mpd

    out_i$mpd_time <- time_mpd

    out_i$nnd_trait <- trait_nnd

    out_i$nnd_time <- time_nnd



    #save the outputs

    arrow::write_parquet(x = out_i,
                         sink = file.path(output_parquet_folder,
                                          paste(output_file_basename,
                                                readr::parse_number(
                                                  tools::file_path_sans_ext(basename(phylos[i]))),
                                                ".gz.parquet",sep = "")))

    # cleanup
    #message("Cleaning up")
    #rm(out_i, fd_out, traits_i, phy_i)
    #gc()

  }#end phylos loop

  return(invisible(NULL))



}#end fx

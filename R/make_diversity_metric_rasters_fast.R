library(terra)
library(sf)
library(arrow)
library(tidyverse)
library(ape)
library(PhyloMeasures)
#' @param min_coverage Any cells with coverage greater than this will be included
#' @param pca_axes number of PCA axes to keep. If left null, PCA won't be done and analyses will use traits themselves
#' @param pca_log_file A csv filename which will be used to store information if PCA reduction was carried out
#' @param mean_noise mean noise (from a random normal dist) to add to each trait to prevent errors with FD
#' @param sd_noise sd noise (from a random normal dist) to add to each trait to prevent errors with FD

#note: can calculate fdi post-hoc

make_diversity_metric_rasters_fast <- function(time_multiphylo,
                                               trait_phylo_folder,
                                               trait_folder,
                                               occurrence_folder,
                                               template_raster,
                                               output_parquet_folder,
                                               output_file_basename,
                                               min_coverage = .01,
                                               overwrite = FALSE,
                                               mean_noise = NULL,
                                               sd_noise = NULL,
                                               pca_axes = NULL,
                                               pca_log_file = NULL){

  # create output folders if needed

  if(!dir.exists(output_parquet_folder)){
    dir.create(output_parquet_folder,recursive = TRUE)}

  if(!is.null(pca_log_file)){

    if(!dir.exists(dirname(pca_log_file))){dir.create(dirname(pca_log_file))}

  }


  # Get md from phylos

  phylos <- list.files(trait_phylo_folder,
                       pattern = ".tre",
                       full.names = TRUE)


  # get md from traits

  traits <- list.files(trait_folder,
                       pattern = ".rds",
                       full.names = TRUE)

  spp_in_phylo <- read.tree(phylos[1])$tip.label

  # Get md from occurrences

  occ_data <- open_dataset(occurrence_folder)

  occ_spp <- occ_data %>%
    filter(layer >= min_coverage)%>%
    select(species) %>%
    unique() %>%
    mutate(species = gsub(pattern = " ",replacement = "_",x = species))%>%
    filter(species %in% spp_in_phylo)%>%
    collect() %>%
    pull(species)

  occ_sites <- occ_data %>%
    filter(layer >= min_coverage)%>%
    mutate(species = gsub(pattern = " ",replacement = "_",x = species))%>%
    filter(species %in% spp_in_phylo)%>%
    select(cell)%>%
    unique() %>%
    arrange(cell) %>%
    collect() %>%
    pull(cell)

  #make cell by species matrix

    #for pd, colums = species, rows = sites


  cbs  <-  occ_data %>%
        filter(layer >= min_coverage)%>%
        select(species,cell) %>%
        collect()

  cbs  <- cbs %>%
    arrange(cell) %>%
    mutate(presence = 1) %>%
    mutate(species = gsub(pattern = " ",replacement = "_",x = species))%>%
    filter(species %in% spp_in_phylo)%>%
    pivot_wider(values_from = presence,
                names_from = species,
                values_fill = 0) %>%
    column_to_rownames(var = "cell")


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

    # Convert to PCA if needed

    if(!is.null(pca_axes)){

      pca_i <- prcomp(x = traits_i)
      sum_pca_i <- summary(pca_i)

      message("Cumulative Proportion of variance explained by ",
              pca_axes," PCA axes: ",
              sum_pca_i$importance[3,pca_axes])

        #log pca metadata

          if(!is.null(pca_log_file)){

            pca_notes <- data.frame(traits = traits[i],
                                   n_axes = pca_axes,
                                   prop_var_exp=sum_pca_i$importance[3,pca_axes])

            if(!file.exists(pca_log_file)){
              csv_colnames = TRUE
            }else{
                csv_colnames = FALSE
                }

            write.table(x = pca_notes,
                      file = pca_log_file,
                      append = TRUE,
                      col.names = csv_colnames,
                      sep = ",",
                      row.names = FALSE)



          }

      traits_i <- pca_i$x[,1:pca_axes]


    }#end pca bit


    # Add noise if needed (can help prevent rare errors in fd calc)

      if(!is.null(mean_noise) & !is.null(sd_noise)){

        traits_i <- traits_i + rnorm(n = length(traits_i),
                                     mean = mean_noise,
                                     sd = sd_noise)

      }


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

    # generate output rasters

    out_i <- data.frame(cell = occ_sites,
                        pd_trait = NA,
                        pdi_trait = NA,
                        pd_time = NA,
                        pdi_time = NA,
                        fd = NA)

    # PD stuff

      out_i$pd_trait <- PhyloMeasures::pd.query(tree = phy_i,
                              matrix = cbs,
                              standardize = FALSE)


      out_i$pdi_trait <- PhyloMeasures::pd.query(tree = phy_i,
                                          matrix = cbs,
                                          standardize = TRUE)

      out_i$pd_time <- PhyloMeasures::pd.query(tree = time_phy_i,
                                                matrix = cbs,
                                                standardize = FALSE)


      out_i$pdi_time <- PhyloMeasures::pd.query(tree = time_phy_i,
                                                 matrix = cbs,
                                                 standardize = TRUE)

    # FD stuff

      # trait matrix species = rows, traits = columns
      # comm matrix, sites = rows, species = columns


      fd_out <- fundiversity::fd_fric(traits = traits_i,
                            sp_com = cbs,
                            stand = FALSE)


      if(any(fd_out$site != out_i$cell)){

        stop("mismatch in site arrangement")

      }

      out_i$fd <- fd_out$FRic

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

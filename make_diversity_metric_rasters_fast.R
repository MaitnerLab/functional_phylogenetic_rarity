library(terra)
library(sf)
library(arrow)
library(tidyverse)
library(ape)
library(PhyloMeasures)

phylo_folder <- "phylogenies/output/shared_traits/mammals/"
trait_folder <- "trait_data/output/shared_traits/mammals/"
occurrence_folder <- "spatial_data/mammals/mammal_tidy/"
template_raster <- rast("spatial_data/template/template.tif")
output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/shared_traits/mammals"
output_file_basename = "mammal_shared_traits_pd_fd"

#' @param min_coverage Any cells with coverage greater than this will be included
#note: can calculate fdi post-hoc

options(future.globals.maxSize= 4000*1024^2)


make_diversity_metric_rasters_fast <- function(phylo_folder,
                                          trait_folder,
                                          occurrence_folder,
                                          template_raster,
                                          output_parquet_folder,
                                          output_file_basename,
                                          min_coverage = .01,
                                          overwrite = FALSE){

  # create output folders if needed

  if(!dir.exists(output_parquet_folder)){
    dir.create(output_parquet_folder,recursive = TRUE)}


  # Get md from occurrences

  occ_data <- open_dataset(occurrence_folder)

  occ_spp <- occ_data %>%
    filter(layer >= min_coverage)%>%
    select(species) %>%
    unique() %>%
    mutate(species = gsub(pattern = " ",replacement = "_",x = species))%>%
    collect() %>%
    pull(species)

  occ_sites <- occ_data %>%
    filter(layer >= min_coverage)%>%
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
    pivot_wider(values_from = presence,
                names_from = species,
                values_fill = 0) %>%
    column_to_rownames(var = "cell")


  # Get md from phylos

  phylos <- list.files(phylo_folder,
                       pattern = ".tre",
                       full.names = TRUE)

  # get md from traits

  traits <- list.files(trait_folder,
                       pattern = ".rds",
                       full.names = TRUE)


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

    if(tools::file_path_sans_ext(basename(phylos[i])) !=
       tools::file_path_sans_ext(basename(traits[i])) ){

      stop("filename mismatch")

    }


    # prune tree to only include species with spatial data

      phy_i <- drop.tip(phy = phy_i,
               tip = base::setdiff(x = phy_i$tip.label,
                                   y = occ_spp))

    # prune traits to only include species with spatial data

      traits_i <- traits_i[which(rownames(traits_i) %in% occ_spp),]

    # generate output rasters

    out_i <- data.frame(cell = occ_sites,
                        pd = NA,
                        pdi = NA,
                        fd = NA)

    # PD stuff

      out_i$pd <- PhyloMeasures::pd.query(tree = phy_i,
                              matrix = cbs,
                              standardize = FALSE)


      out_i$pdi <- PhyloMeasures::pd.query(tree = phy_i,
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
      message("Cleaning up")
      rm(out_i, fd_out, traits_i, phy_i)
      gc()

  }#end phylos loop

  return(invisible(NULL))

}#end fx

#'@description
#'Inputs:
#'1) directory containing range maps
#'2) raster
#'3) output directory
#'Output: one parquet file for each species containing 1) species name, and 2) cell number they occur in
#'
#'
library(sf)
library(terra)
library(arrow)
library(tidyverse)

output_raster <- rast("spatial_data/template/template.tif")


birdlife_to_sparse(input_directory = "spatial_data/birds/",
               output_raster ,
               output_directory = "spatial_data/birds/bird_tidy",
               presence_to_keep = c(1),
               origin_to_keep = c(1,2,3,5,6),
               seasonal_to_keep = c(1:5),
               terrestrial_only = TRUE, #note that this leaves out partially terrestrial stuff like seals
               families_to_omit = c("OTARIIDAE",
                                    "PHOCIDAE",
                                    "ODOBENIDAE"), #toss the seals
               genera_to_omit = c("Enhydra") #toss the sea otter
){



}

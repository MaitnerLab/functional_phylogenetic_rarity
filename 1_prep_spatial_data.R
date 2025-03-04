#' @note
#' This portion of the code is designed to rasterize range maps and convert them to tidy format


# Load required packages
library(sf)
library(terra)
library(arrow)
library(tidyverse)


# Get the designated output raster

output_raster <- rast("spatial_data/template/template.tif")

# Do mammals


  iucn_to_sparse(input_directory = "spatial_data/mammals/",
                 output_raster = output_raster ,
                 output_directory = "spatial_data/mammals/mammal_tidy",
                 presence_to_keep = c(1),
                 origin_to_keep = c(1,2,3,5,6),
                 seasonal_to_keep = c(1:5),
                 terrestrial_only = TRUE, #note that this leaves out partially terrestrial stuff like seals
                 families_to_omit = c("OTARIIDAE",
                                      "PHOCIDAE",
                                      "ODOBENIDAE"), #toss the seals
                 genera_to_omit = c("Enhydra") #toss the sea otter
                )

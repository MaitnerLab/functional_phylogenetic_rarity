#' @note
#' This portion of the code is designed to rasterize range maps and convert them to tidy format



# Load required packages
#devtools::install_github("eliotmiller/clootl")
library(sf)
library(terra)
library(arrow)
library(tidyverse)
library(clootl)


# Get the designated output raster

output_raster <- rast("spatial_data/template/template.tif")

# gadm <- st_read("spatial_data/countries/gadm_land.gpkg") %>%
#   st_transform(crs = st_crs(output_raster))
#
#simplify then buffer to shrink the object size a bit

# gadm <- gadm %>%
#   st_simplify(dTolerance = 100)%>%
#   st_buffer(dist = 1000)
#
# gadm %>%
#   st_write(dsn = "spatial_data/countries/gadm_land_1km_buffer.gpkg",append=FALSE)

continent_polygons <- st_read("spatial_data/countries/gadm_land_1km_buffer.gpkg")

sf::sf_use_s2(use_s2 = FALSE)

#plot(continent_polygons)

if(st_crs(continent_polygons)!=st_crs(output_raster)){
  stop("Check projections")
}


# Do mammals

  source("R/iucn_to_sparse.R")

  iucn_to_sparse(input_directory = "spatial_data/mammals/",
                 output_raster = output_raster ,
                 output_directory = "spatial_data/mammals/mammal_tidy",
                 continent_polygons = continent_polygons,
                 presence_to_keep = c(1),
                 origin_to_keep = c(1,2,3,5,6),
                 seasonal_to_keep = c(1:3),
                 terrestrial_only = TRUE, #note that this leaves out partially terrestrial stuff like seals
                 families_to_omit = c("OTARIIDAE",
                                      "PHOCIDAE",
                                      "ODOBENIDAE"), #toss the seals
                 genera_to_omit = c("Enhydra") #toss the sea otter
                )


# Do birds

  library(readxl)

  birdlife_taxonomy_table <- read_xlsx(path = "spatial_data/birds/excel_file.xlsx",
                                      skip = 2) # Don't blame me, this is what birdlife intl calls it
                                                # Also, the file formatting is a great example for my students in what NOT to do.

  birdlife_taxonomy_table <-
    birdlife_taxonomy_table %>%
    filter(`Subsp. Seq.` == 0)


  source("R/birdlife_to_sparse.R")


  mct_taxonomy_table <- clootl::taxonomyGet(taxonomy_year = 2023)

  # fix error in synonymy
  mct_taxonomy_table$Birdlife_name[which(mct_taxonomy_table$SCI_NAME=="Strigops habroptila")] <- "Strigops habroptilus"



  birdlife_to_sparse(input_directory = "spatial_data/birds/",
                     output_raster = output_raster,
                     output_directory = "spatial_data/birds/bird_tidy",
                     continent_polygons = continent_polygons,
                     presence_to_keep = c(1),
                     origin_to_keep = c(1,2,3,5,6),
                     seasonal_to_keep = c(1,2,3),
                     birdlife_taxonomy_table = birdlife_taxonomy_table,
                     mct_taxonomy_table = mct_taxonomy_table,
                     orders_to_omit = c("SPHENISCIFORMES",
                                        "PHAETHONTIFORMES",
                                        "PROCELLARIIFORMES"),
                     families_to_omit = c("Sulidae",
                                          "Fregatidae",
                                          "Phalacrocoracidae",
                                          "Pelecanidae",
                                          "Laridae",
                                          "Stercorariidae",
                                          "Alcidae"),
                     tribes_to_omit = c("Phalaropodini"),
                     overwrite = FALSE)

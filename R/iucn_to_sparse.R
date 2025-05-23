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


iucn_to_sparse <- function(input_directory = "spatial_data/mammals/",
               output_raster ,
               output_directory = "spatial_data/mammals/mammal_tidy",
               continent_polygons ,
               presence_to_keep = c(1),
               origin_to_keep = c(1,2,3,5,6),
               seasonal_to_keep = c(1:5),
               terrestrial_only = TRUE, #note that this leaves out partially terrestrial stuff like seals
               families_to_omit = c("OTARIIDAE",
                                    "PHOCIDAE",
                                    "ODOBENIDAE"), #toss the seals
               genera_to_omit = c("Enhydra"), #toss the sea otter
               overwrite = FALSE){

  # Create output dir if needed

  if(!dir.exists(output_directory)){
    dir.create(output_directory,recursive = TRUE)
  }

  # Get input maps

    input_maps <- list.files(path = input_directory,pattern = ".shp$",full.names = TRUE) |>
      st_read()


  # Filter maps

    input_maps <-
    input_maps %>%
      filter(presence %in% presence_to_keep) %>%
      filter(origin %in% origin_to_keep) %>%
      filter(seasonal %in% seasonal_to_keep)

  # Filter out non-terrestrial stuff if requested

    if(terrestrial_only){

      input_maps <-
        input_maps %>%
        filter(terrestria %in% c("true"))

    }

  # Filter families or genera

    input_maps <-
    input_maps %>%
      filter(!family %in% families_to_omit)%>%
      filter(!genus %in% genera_to_omit)


  # Convert to raster CRS

    input_maps <-
    input_maps %>%
    st_transform(crs = st_crs(output_raster))

# iterate through species and make parquet files

    map_spp <- input_maps %>%
      select(sci_name) %>%
      st_drop_geometry()%>%
      unique()%>%
      pull(sci_name)

  # skip any species that are already done (optionally)

    if(!overwrite){

      output_datasets <- arrow::open_dataset(output_directory)

      if(nrow(output_datasets)>0){

        done_spp <- output_datasets %>%
          select(species) %>%
          unique()%>%
          collect()%>%
          pull(species)

        map_spp <- setdiff(map_spp,done_spp)

        rm(done_spp)


      }

      rm(output_datasets)


    }




  for(i in 1:length(map_spp)){


    spp_i <- map_spp[i]

    message("Processing species ",i," of ",length(map_spp),": ",spp_i)


    map_i <- input_maps %>%
      filter(sci_name %in% spp_i)



    # crop out any water if a land polygon is supplied

    if(!is.null(continent_polygons)){

      if(any(!st_is_valid(map_i))){

        map_i <- st_make_valid(map_i)

      }

      map_i_cropped <- st_intersection(x = map_i,
                                       y = continent_polygons)

      if(nrow(map_i_cropped)==0){

        message(spp_i," range was cropped out of existence")
        rm(map_i,spp_i,map_i_cropped)


        next}

      if(any(st_area(map_i) != st_area(map_i_cropped))){

        message(spp_i, " range was cropped")

      }

      map_i <- map_i_cropped

      rm(map_i_cropped)

    } #end continent cropping

    raster_i <- rasterize(x = map_i %>% vect(),
                          y = output_raster,
                          cover=TRUE,
                          touches = TRUE)


    # convert to tidyformat df


      occupied_cells_i <- which(values(!is.na(raster_i)))

      out_df_i <- data.frame(species = spp_i,
                             cell = occupied_cells_i,
                             pct_cover = raster_i[occupied_cells_i])


    # write output at parquet

      write_parquet(x = out_df_i,
                    sink = file.path(output_directory,
                                     paste(gsub(pattern = " ",
                                                replacement = "_",
                                                x = spp_i),".gz.parquet",sep = "")),
                    compression = "gzip")


    # cleanup

      rm(raster_i,map_i,out_df_i,spp_i,occupied_cells_i)

  }


  return(invisible(NULL))




}#end IUCN to spare fx

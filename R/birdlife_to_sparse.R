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

birdlife_to_sparse(input_directory = "spatial_data/birds/",
                   output_raster ,
                   output_directory = "spatial_data/birds/bird_tidy",
                   continent_polygons = NULL,
                   presence_to_keep = c(1),
                   origin_to_keep = c(1,2,3,5,6),
                   seasonal_to_keep = c(1,2,3),
                   birdlife_taxonomy_table,
                   mct_taxonomy_table,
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
                   overwrite = FALSE
                   ){


  # Create output dir if needed

    if(!dir.exists(output_directory)){
      dir.create(output_directory,recursive = TRUE)
    }

  # Get input maps

    input_maps <- list.files(path = input_directory,
                             pattern = ".gpkg$",
                             full.names = TRUE) |>
      st_read()

  # Filter maps

    input_maps <-
      input_maps %>%
      filter(presence %in% presence_to_keep) %>%
      filter(origin %in% origin_to_keep) %>%
      filter(seasonal %in% seasonal_to_keep)

    gc()

  # Append taxonomy

  input_maps <-
  input_maps %>%
    left_join(y = birdlife_taxonomy_table %>%
                select(Order,`Family name`,Subfamily,Tribe,
                       `Scientific name`,SISRecID),
              by = c("sisid" = "SISRecID"))

  # Update to match McTavish names

  mct_taxonomy_lookup <- mct_taxonomy_table %>%
      select(SCI_NAME,Birdlife_name) %>%
    filter(SCI_NAME != Birdlife_name)


  max_syns <- mct_taxonomy_lookup %>%
    mutate(n_names = str_count(string = Birdlife_name,pattern = ";")+1)%>%
    arrange(-n_names)%>%
    slice_head(n = 1)%>%
    pull(n_names)

  mct_taxonomy_lookup <- mct_taxonomy_lookup %>%
    separate_wider_delim(cols = Birdlife_name,
                         delim = ";",
                         names = as.character(1:max_syns),
                         too_few = "align_start")%>%
    pivot_longer(cols = 2:(max_syns+1),
                 values_to = "bl_name")%>%
    select(-name)%>%
    na.omit()%>%
    unique()%>%
    rename(mct_name = SCI_NAME)


  for(i in 1:nrow(input_maps)){

    input_maps$sci_name[which(input_maps$sci_name == mct_taxonomy_lookup$bl_name[i])] <- mct_taxonomy_lookup$mct_name[i]
    input_maps$`Scientific name`[which(input_maps$`Scientific name` == mct_taxonomy_lookup$bl_name[i])] <- mct_taxonomy_lookup$mct_name[i]

  }

  # Filter by higher taxonomy

    input_maps <-
      input_maps %>%
      filter(!Order %in% orders_to_omit)%>%
      filter(!`Family name` %in% families_to_omit)%>%
      filter(!Tribe %in% tribes_to_omit)

    gc()

  # Convert to raster CRS

    input_maps <-
      input_maps %>%
      st_transform(crs = st_crs(output_raster))

  # Get list of species to map

    map_spp <- input_maps %>%
      select(sci_name) %>%
      st_drop_geometry() %>%
      unique() %>%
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

  # Iterate through species and make parquet files

    for(i in 1:length(map_spp)){

      spp_i <- map_spp[i]

      message("Processing species ",i," of ",length(map_spp),": ",spp_i)

      # pull the relevant polygons

        map_i <- input_maps %>%
          filter(sci_name %in% spp_i)

      # filter out the rare MULTISURFACE class, which breaks things.

        map_i <- map_i %>%
          filter(!is.na(st_is_valid(geom)))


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


        # Remove lines from the polygons.

          map_i <- svc(x = map_i)

          geom_types <- sapply(1:length(map_i),
                               function(i){ geomtype(map_i[i, ])})

          map_i <- map_i[which(geom_types != "lines")]


      # rasterize

        raster_i <- rasterize(x = map_i,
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

      rm(raster_i,map_i,out_df_i,spp_i,occupied_cells_i, geom_types)

    }


  return(invisible(NULL))




}#end BirdLife to sparse fx



#' @note
#' This portion of the code generates time and trait scaled PD/PDi and FD(/FDI?) rasters

########################################################################


source("R/make_diversity_metric_rasters_fast.R")
library(terra)


# Shared traits

  # Mammals


      # Set options needed for FD calculation

        options(future.globals.maxSize= 4000*1024^2)

        #To toggle off parallelization
          options(fundiversity.memoise = FALSE)

        # To toggle on parallelization
          # options(fundiversity.memoise = TRUE)
          # future::plan(future::multisession, workers = 2)  # Only 2 cores are used


    make_diversity_metric_rasters_fast(  time_multiphylo = readRDS("phylogenies/mammal_trees.rds"),
                                         trait_phylo_folder = "phylogenies/output/shared_traits/mammals/",
                                         trait_folder = "trait_data/output/shared_traits/mammals/",
                                         occurrence_folder = "spatial_data/mammals/mammal_tidy/",
                                         template_raster = rast("spatial_data/template/template.tif"),
                                         output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/shared_traits/mammals",
                                         output_file_basename = "mammal_shared_traits_pd_fd",
                                         min_coverage = 0.01,
                                         overwrite = FALSE,
                                         mean_noise = NULL,
                                         sd_noise = NULL,
                                         pca_axes = NULL,
                                         pca_log_file = NULL)




  # Birds
    options(future.globals.maxSize= 6000*1024^2) #~6gb

    make_diversity_metric_rasters_fast(  time_multiphylo = readRDS("phylogenies/bird_trees.rds"),
                                         trait_phylo_folder = "phylogenies/output/shared_traits/birds/",
                                         trait_folder = "trait_data/output/shared_traits/birds/",
                                         occurrence_folder = "spatial_data/birds/bird_tidy/",
                                         template_raster = rast("spatial_data/template/template.tif"),
                                         output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/shared_traits/birds",
                                         output_file_basename = "bird_shared_traits_pd_fd",
                                         min_coverage = 0.01,
                                         overwrite = FALSE,
                                         mean_noise = 1e-9,
                                         sd_noise = 1e-9,
                                         pca_axes = NULL,
                                         pca_log_file = NULL) # adding a tiny amount of variation to each trait to prevent errors with calculating FD


# Unique traits

  # Mammals


    # Set options needed for FD calculation

      options(future.globals.maxSize= 4000*1024^2)

    #To toggle off parallelization
      options(fundiversity.memoise = FALSE)

    # To toggle on parallelization
      # options(fundiversity.memoise = TRUE)
      # future::plan(future::multisession, workers = 2)  # Only 2 cores are used

    # Note: much faster when using PCA with 2 axes, but only captures about 80% of variation
    make_diversity_metric_rasters_fast(  time_multiphylo = readRDS("phylogenies/mammal_trees.rds"),
                                         trait_phylo_folder = "phylogenies/output/unique_traits/mammals/",
                                         trait_folder = "trait_data/output/unique_traits/mammals/",
                                         occurrence_folder = "spatial_data/mammals/mammal_tidy/",
                                         template_raster = rast("spatial_data/template/template.tif"),
                                         output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/unique_traits/mammals",
                                         output_file_basename = "mammal_unique_traits_pd_fd",
                                         min_coverage = 0.01,
                                         overwrite = FALSE,
                                         mean_noise = 1e-9,
                                         sd_noise = 1e-9,
                                         pca_axes = 2,
                                         pca_log_file = "trait_data/output/unique_traits/pca_stats/mammals_unique.csv"
                                         )

    make_diversity_metric_rasters_fast(  time_multiphylo = readRDS("phylogenies/mammal_trees.rds"),
                                         trait_phylo_folder = "phylogenies/output/unique_traits/mammals/",
                                         trait_folder = "trait_data/output/unique_traits/mammals/",
                                         occurrence_folder = "spatial_data/mammals/mammal_tidy/",
                                         template_raster = rast("spatial_data/template/template.tif"),
                                         output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/unique_traits/mammals_no_pca",
                                         output_file_basename = "mammal_unique_traits_pd_fd_no_pca",
                                         min_coverage = 0.01,
                                         overwrite = FALSE,
                                         mean_noise = 1e-9,
                                         sd_noise = 1e-9,
                                         pca_axes = NULL,
                                         pca_log_file = NULL)


  # Birds
    options(future.globals.maxSize= 6000*1024^2) #~6gb

    make_diversity_metric_rasters_fast(  time_multiphylo = readRDS("phylogenies/bird_trees.rds"),
                                         trait_phylo_folder = "phylogenies/output/unique_traits/birds/",
                                         trait_folder = "trait_data/output/unique_traits/birds/",
                                         occurrence_folder = "spatial_data/birds/bird_tidy/",
                                         template_raster = rast("spatial_data/template/template.tif"),
                                         output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/unique_traits/birds",
                                         output_file_basename = "bird_unique_traits_pd_fd",
                                         min_coverage = 0.01,
                                         overwrite = FALSE,
                                         mean_noise = NULL,
                                         sd_noise = NULL,
                                         pca_axes = 2,
                                         pca_log_file = "trait_data/output/unique_traits/pca_stats/birds_unique.csv"
                                         )

    options(future.globals.maxSize= 6000*1024^2) #~6gb
    make_diversity_metric_rasters_fast(  time_multiphylo = readRDS("phylogenies/bird_trees.rds"),
                                         trait_phylo_folder = "phylogenies/output/unique_traits/birds/",
                                         trait_folder = "trait_data/output/unique_traits/birds/",
                                         occurrence_folder = "spatial_data/birds/bird_tidy/",
                                         template_raster = rast("spatial_data/template/template.tif"),
                                         output_parquet_folder = "spatial_data/output/pd_and_fd_tidy/unique_traits/birds_no_pca",
                                         output_file_basename = "bird_unique_traits_pd_fd_no_pca",
                                         min_coverage = 0.01,
                                         overwrite = FALSE,
                                         mean_noise = 1e-9,
                                         sd_noise = 1e-9,
                                         pca_axes = NULL,
                                         pca_log_file = NULL
                                         )



##############



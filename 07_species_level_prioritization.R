#Species-level prioritization

# This chunk will prioritize species based on rarity (functional vs phylogenetic-time vs phylogenetic-trait)

source("R/calculate_novelty.R")


# shared traits

  # mammals
    calculate_novelty(
      time_multiphylo = readRDS("phylogenies/mammal_trees.rds"),
      trait_phylo_folder = "phylogenies/output/shared_traits/mammals/",
      trait_folder = "trait_data/output/shared_traits/mammals/",
      output_parquet_folder = "novelty_data/output/shared_traits/mammals",
      output_file_basename = "mammal_shared_traits_novelty",
      occurrence_folder = "spatial_data/mammals/mammal_tidy/",
      min_coverage = 0.01,
      overwrite = FALSE)


  # birds
    calculate_novelty(
      time_multiphylo = readRDS("phylogenies/bird_trees.rds"),
      trait_phylo_folder = "phylogenies/output/shared_traits/birds/",
      trait_folder = "trait_data/output/shared_traits/birds/",
      output_parquet_folder = "novelty_data/output/shared_traits/birds",
      output_file_basename = "bird_shared_traits_novelty",
      occurrence_folder = "spatial_data/birds/bird_tidy/",
      min_coverage = 0.01,
      overwrite = FALSE)


# unique traits

  # mammals
    calculate_novelty(
      time_multiphylo = readRDS("phylogenies/mammal_trees.rds"),
      trait_phylo_folder = "phylogenies/output/unique_traits/mammals/",
      trait_folder = "trait_data/output/unique_traits/mammals/",
      output_parquet_folder = "novelty_data/output/unique_traits/mammals",
      output_file_basename = "mammal_unique_traits_novelty",
      occurrence_folder = "spatial_data/mammals/mammal_tidy/",
      min_coverage = 0.01,
      overwrite = FALSE)


  # birds
    calculate_novelty(
      time_multiphylo = readRDS("phylogenies/bird_trees.rds"),
      trait_phylo_folder = "phylogenies/output/unique_traits/birds/",
      trait_folder = "trait_data/output/unique_traits/birds/",
      output_parquet_folder = "novelty_data/output/unique_traits/birds",
      output_file_basename = "bird_unique_traits_novelty",
      occurrence_folder = "spatial_data/birds/bird_tidy/",
      min_coverage = 0.01,
      overwrite = FALSE)

# script to compare trait, time, and molecular data.
# For this, I'll limit data to overlapping sets of species rather than using imputed data


library(ape)
library(caper)
library(funrar)
library(tidyverse)

if(!file.exists("novelty_data/output/molecular_v_time_v_traits/mammal_novelty_comparisons.RDS")){


# Source: Upham, Esselstyn & Jetz (2019, PLOS Biology) DNA-only mammal phylogeny (VertLife), 4099
# species with genetic data, branch lengths in molecular substitutions (non-ultrametric). Same study
# as the completed/node-dated trees (5911 sp) that back the time-scaled trees below (rtrees mammal backbone).
mammal_tree_molecular <- read.tree("phylogenies/mammal_molecular_tree.newick")
mammal_tree_time <- readRDS("phylogenies/mammal_trees.rds")
mammal_tree_shared_traits_folder <- "phylogenies/output/shared_traits/mammals/"
mammal_tree_unique_traits_folder <- "phylogenies/output/unique_traits/mammals/"


mammal_shared_traits_folder <- "trait_data/output/shared_traits/mammals/"
mammal_unique_traits_folder <- "trait_data/output/unique_traits/mammals/"

# Clean up the molecular tree names

mammal_tree_molecular$tip.label <- sapply(X = mammal_tree_molecular$tip.label,
       FUN = function(x){
         paste(strsplit(x = x,split = "_")[[1]][1:2],collapse = "_")
       }) %>% as.vector()

# We want to compare:

  # trait-scaled
  # time scaled
  # molecular
  # traits

# Output: long format: tree, taxon, various metrics

out <- NULL

for(i in 1:length(list.files(mammal_tree_shared_traits_folder))){

  message("Processing tree ",i," of ",length(list.files(mammal_tree_shared_traits_folder)))

  # Load data

    shared_traits_i <- readRDS(list.files(mammal_shared_traits_folder,full.names = TRUE)[i])
    unique_traits_i <- readRDS(list.files(mammal_unique_traits_folder,full.names = TRUE)[i])

    tree_shared_traits_i <- read.tree(list.files(mammal_tree_shared_traits_folder,full.names = TRUE)[i])
    tree_unique_traits_i <- read.tree(list.files(mammal_tree_unique_traits_folder,full.names = TRUE)[i])

    tree_time_i <- mammal_tree_time[[readr::parse_number(tools::file_path_sans_ext(basename(list.files(mammal_tree_shared_traits_folder)[i])))]]

  # Prune data

    tree_molecular_i <- mammal_tree_molecular %>%
      drop.tip(tip =       setdiff(mammal_tree_molecular$tip.label,
                                   tree_time_i$tip.label))

    tree_time_i <- tree_time_i %>%
      drop.tip(tip =       setdiff(tree_time_i$tip.label,
                                   mammal_tree_molecular$tip.label))

    tree_shared_traits_i <- tree_shared_traits_i %>%
      drop.tip(tip =       setdiff(tree_shared_traits_i$tip.label,
                                   mammal_tree_molecular$tip.label))

    tree_unique_traits_i <- tree_unique_traits_i %>%
      drop.tip(tip =       setdiff(tree_unique_traits_i$tip.label,
                                   mammal_tree_molecular$tip.label))


    shared_traits_i <- shared_traits_i[tree_molecular_i$tip.label,]
    unique_traits_i <- unique_traits_i[tree_molecular_i$tip.label,]

  # Calculate metrics

    out_i <- data.frame(species = tree_molecular_i$tip.label,
                        ed_trait_unique = NA,
                        ed_trait_shared = NA,
                        ed_time = NA,
                        ed_molecular = NA,
                        fu_unique = NA,
                        fd_unique = NA,
                        fu_shared = NA,
                        fd_shared = NA)

    # ED stuff
    # note:using caper because it was 20x faster in time trials than picante and they gave identical results


    ed_trait_unique <- caper::ed.calc(cm = tree_unique_traits_i,
                                      polytomy.cf = "none")

    ed_trait_shared <- caper::ed.calc(cm = tree_shared_traits_i,
                                      polytomy.cf = "none")

    ed_time <- caper::ed.calc(cm = tree_time_i,
                              polytomy.cf = "none")

    ed_molecular <- caper::ed.calc(cm = tree_molecular_i,
                              polytomy.cf = "none")

    ed_trait_unique <- ed_trait_unique$spp
    ed_trait_shared <- ed_trait_shared$spp
    ed_time <- ed_time$spp
    ed_molecular <- ed_molecular$spp

    #reorder ed to match output file

    rownames(ed_trait_shared) <- NULL
    rownames(ed_trait_unique) <- NULL
    rownames(ed_time) <- NULL
    rownames(ed_molecular) <- NULL

    ed_trait_shared <- ed_trait_shared %>%
      column_to_rownames(var="species")

    ed_trait_unique <- ed_trait_unique %>%
      column_to_rownames(var="species")

    ed_time <- ed_time %>%
      column_to_rownames(var="species")

    ed_molecular <- ed_molecular %>%
      column_to_rownames(var="species")


    ed_trait_unique <- ed_trait_unique[out_i$species,,drop=FALSE]
    ed_trait_shared <- ed_trait_shared[out_i$species,,drop=FALSE]
    ed_time <- ed_time[out_i$species,,drop=FALSE]
    ed_molecular <- ed_molecular[out_i$species,,drop=FALSE]

    if(!all(rownames(ed_trait_shared)==out_i$species)){
      stop("ordering mismatch with ED")
    }

    if(!all(rownames(ed_trait_unique)==out_i$species)){
      stop("ordering mismatch with ED")
    }

    if(!all(rownames(ed_time)==out_i$species)){
      stop("ordering mismatch with ED")
    }

    if(!all(rownames(ed_molecular)==out_i$species)){
      stop("ordering mismatch with ED")
    }



    out_i$ed_trait_unique <- ed_trait_unique$ED
    out_i$ed_trait_shared <- ed_trait_shared$ED

    out_i$ed_time <- ed_time$ED
    out_i$ed_molecular <- ed_molecular$ED



    # FD stuff

    # trait matrix species = rows, traits = columns
    # comm matrix, sites = rows, species = columns

    # get species x species distance matrix (needed by funrar)

    trait_dist_shared <- compute_dist_matrix(traits_table = shared_traits_i,
                                      metric = "euclidean",
                                      center = FALSE,
                                      scale=FALSE)

    trait_dist_unique <- compute_dist_matrix(traits_table = unique_traits_i,
                                             metric = "euclidean",
                                             center = FALSE,
                                             scale=FALSE)


    fu_unique <- uniqueness_tidy(dist_matrix = trait_dist_unique,
                          com_df = out_i %>%
                            dplyr::select(species),
                          sp_col = "species")

    fd_unique <- distinctiveness_global(dist_obj = trait_dist_unique)

    fu_shared <- uniqueness_tidy(dist_matrix = trait_dist_shared,
                                 com_df = out_i %>%
                                   dplyr::select(species),
                                 sp_col = "species")

    fd_shared <- distinctiveness_global(dist_obj = trait_dist_shared)



    # reorder outputs as needed

    fu_unique <- fu_unique %>%
      column_to_rownames(var="species")

    fd_unique <- fd_unique %>%
      column_to_rownames(var="species")

    fu_shared <- fu_shared %>%
      column_to_rownames(var="species")

    fd_shared <- fd_shared %>%
      column_to_rownames(var="species")


    fu_unique <- fu_unique[out_i$species,,drop=FALSE]
    fd_unique <- fd_unique[out_i$species,,drop=FALSE]

    fu_shared <- fu_shared[out_i$species,,drop=FALSE]
    fd_shared <- fd_shared[out_i$species,,drop=FALSE]

    if(!all(rownames(fu_unique)==out_i$species)){
      stop("ordering mismatch with FunUniq")
    }

    if(!all(rownames(fd_unique)==out_i$species)){
      stop("ordering mismatch with FunDist")
    }

    if(!all(rownames(fu_shared)==out_i$species)){
      stop("ordering mismatch with FunUniq")
    }

    if(!all(rownames(fd_shared)==out_i$species)){
      stop("ordering mismatch with FunDist")
    }


    out_i$fu_unique <- fu_unique$Ui

    out_i$fd_unique <- fd_unique$global_di

    out_i$fu_shared <- fu_shared$Ui

    out_i$fd_shared <- fd_shared$global_di

  # concatenate output

    out <- bind_rows(out,out_i)


}

if(!file.exists("novelty_data/output/molecular_v_time_v_traits/mammal_novelty_comparisons.RDS")){

  saveRDS(object = out,
          file = "novelty_data/output/molecular_v_time_v_traits/mammal_novelty_comparisons.RDS")


}#end if


}# end if statement

###############

head(out)
cor(out %>% dplyr::select(-species))
# fu shared ~ trait .35, time = 0.12, ~ molecular = 0.12
# fu unique ~ trait .72, , time = 0.36, ~ molecular = 0.32

traits <- read.csv(file = "trait_data/Amniote_trait_db/Data_Files/Amniote_Database_Aug_2015.csv",
                   na.strings = "-999") %>%
  filter(class %in% c("Aves","Mammalia")) %>%
  mutate(scientific_name = paste(genus," ",species,sep = ""))

# do these hold if we only include species where we have complete data?

traits <- read.csv(file = "trait_data/Amniote_trait_db/Data_Files/Amniote_Database_Aug_2015.csv",
                   na.strings = "-999") %>%
  filter(class %in% c("Mammalia")) %>%
  mutate(scientific_name = paste(genus," ",species,sep = ""))


shared_traits <- c("adult_body_mass_g","litter_or_clutch_size_n")

unique_traits <- c("adult_body_mass_g","adult_svl_cm","female_maturity_d",
                   "gestation_d","litter_or_clutch_size_n",
                   "litters_or_clutches_per_y","longevity_y","weaning_d")


# complete shared coverage

shared_species <- traits %>%
  dplyr::select(scientific_name,all_of(shared_traits))%>%
  na.omit()%>%
  dplyr::select(scientific_name)%>%
  mutate(scientific_name = gsub(pattern = " ",replacement = "_",x = scientific_name)) %>%
  pull(scientific_name)

out %>%
  filter(species %in% shared_species)%>%
  dplyr::select(-species) %>%
  cor()%>%
  .["fu_shared",]

# fu shared ~ trait .36, time = 0.11, ~ molecular = 0.12


unique_species <- traits %>%
  dplyr::select(scientific_name,all_of(unique_traits))%>%
  na.omit()%>%
  dplyr::select(scientific_name)%>%
  mutate(scientific_name = gsub(pattern = " ",replacement = "_",x = scientific_name)) %>%
  pull(scientific_name)

out %>%
  filter(species %in% unique_species)%>%
  dplyr::select(-species) %>%
  cor()%>%
  .["fu_unique",]

# fu unique ~ trait .69, , time = 0.41, ~ molecular = 0.39


# So, it looks like molecular is comparable to time, even when we exclude inferred traits.
# Note also that the correspondence for all 3 improves with the number of traits considered!



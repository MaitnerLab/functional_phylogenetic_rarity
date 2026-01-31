rescale_multiphylo <- function(multiphylo,
                               traits,
                               output_folder,
                               base_name,
                               rescale_traits = TRUE,
                               output_traits_folder,
                               traits_base_name,
                               overwrite = FALSE){

  # make output if needed

    if(!dir.exists(output_folder)){
      dir.create(output_folder,
                 recursive = TRUE)
    }

    if(!dir.exists(output_traits_folder)){
      dir.create(output_traits_folder,
                 recursive = TRUE)
    }



  # iterate through phylos

  for(i in 1:length(multiphylo)){

    message("Handling tree ",i," of ",length(multiphylo))

    # skip done trees/traits if overwrite == FALSE
    if(!overwrite){

      if(file.exists(file.path(output_folder,paste(base_name,i,".tre",sep = ""))) &
         file.exists(file.path(output_traits_folder,paste(traits_base_name,i,".rds",sep = "")))){

        message("Already processed, skipping")
        next
      }


    }

    phy_i <- multiphylo[[i]]

    spp_i <- phy_i$tip.label

    traits_i <-
    traits %>%
      rename(species = 1) %>%
      mutate(species = gsub(pattern = " ",
                            replacement = "_",
                            x = species))%>%
      filter(species %in% spp_i)

    if(rescale_traits){

      traits_i[2:ncol(traits_i)] <- scale(traits_i[2:ncol(traits_i)],
                                      center = TRUE,
                                      scale = TRUE)

    }

    scaled_tree_i <- traittree::scale_branches_multidimensional(tree = phy_i,
                                                                traits = traits_i,
                                                                rate = FALSE,
                                                                return_traits = TRUE)

      # save tree

        write.tree(phy = scaled_tree_i$tree,
                   file =file.path(output_folder,paste(base_name,i,".tre",sep = ""))
                   )

      # save traits

        saveRDS(object = scaled_tree_i$traits,
                file = file.path(output_traits_folder,paste(traits_base_name,i,".rds",sep = ""))
                )


  } # i loop

  return(invisible(NULL))

} #end fx

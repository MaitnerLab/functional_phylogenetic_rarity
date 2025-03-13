rescale_multiphylo <- function(multiphylo,
                               traits,
                               output_folder,
                               base_name,
                               rescale_traits = TRUE){

  # make output if needed

    if(!dir.exists(output_folder)){
      dir.create(output_folder,
                 recursive = TRUE)
    }

  # iterate through phylos

  for(i in 1:length(multiphylo)){

    message("Handling tree ",i," of ",length(multiphylo))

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

      traits[2:ncol(traits)] <- scale(traits[2:ncol(traits)],center = TRUE,scale = TRUE)

    }

    scaled_tree_i <- traittree::scale_branches_multidimensional(tree = phy_i,
                                                                traits = traits_i,
                                                                rate = FALSE)

    write.tree(phy = scaled_tree_i,
               file =file.path(output_folder,paste(base_name,i,".tre",sep = ""))
               )


  } # i loop

  return(invisible(NULL))

} #end fx

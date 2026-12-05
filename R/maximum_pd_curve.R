source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")
source("R/robust_convhulln.R")
source("R/GreedyMMD_v2.R")

maximum_pd_curve <- function(tree,
                             traits,
                             output_dir,
                             base_file_name,
                             pct_iter = seq(10,100)){

  # Make output dir if needed
    #
    # if(!dir.exists(output_dir)){
    #
    #   dir.create(output_dir,
    #              recursive = TRUE)
    # }

  # Make DF

    max_pd <- data.frame(n_species =round((pct_iter*.01)*nrow(traits)),
                         FD = NA)

  # Compute the cophenetic distance matrix ONCE and reuse it for every GreedyMMD_v2 call
  # (otherwise it is recomputed at each richness level, which is expensive for large trees)

    D_cophen <- cophenetic(tree)

  for(f in 1:length(max_pd$n_species)){

    #print(f)

    spp_to_sample <- max_pd$n_species[f]


    #select species

    #greedyfd breaks when given k = all species, so ifelse workaround here

    if(f == 1){

      greedy_mmd_out <- GreedyMMD_v2(Tree = tree,
                                  k = spp_to_sample,
                                  starting_species = NULL,
                                  D = D_cophen)

    }

    if(f > 1 & spp_to_sample < nrow(traits)){

      greedy_mmd_out <- GreedyMMD_v2(Tree = tree,
                                     k = spp_to_sample,
                                     starting_species = greedy_mmd_out,
                                     D = D_cophen)

    }

    if(f > 1 & spp_to_sample == nrow(traits)){

      greedy_mmd_out <- tree$tip.label

    }


    #try(max_pd$FD[which(max_pd$n_species==f)] <- robust_convhulln(matrix = traits[which(rownames(traits) %in% greedy_mmd_out),]) )

    max_pd$FD[which(max_pd$n_species == spp_to_sample)] <- robust_convhulln(matrix = traits[which(rownames(traits) %in% greedy_mmd_out),])

        #max_pd$FD[which(max_pd$n_species==f)]<-length(greedy_mmd_out) #used for debugging


  } #end f loop

    # Write output

    if(!is.null(base_file_name)){
      # (re)create the folder here: an empty folder can disappear while the curve is computed
      # (git removes empty folders when deletions inside them are staged)
      if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
      arrow::write_parquet(x = max_pd,
                           sink = file.path(output_dir,
                                            paste(base_file_name,".gz.parquet",
                                                  sep = ""))
      )
    }

    return(max_pd)

}

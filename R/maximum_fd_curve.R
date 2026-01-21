# Modified from Mazel et al 2018
source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")
source("R/GreedyFD_v2.R")

#' @param Traits trait matrix. Rownames should be species, colnames traits
maximum_fd_curve <- function(traits,
                             PenalK,
                             PenalY,
                             output_dir,
                             base_file_name,
                             pct_iter = seq(10,100,10)){

  # Make output dir if needed
    #
    # if(!dir.exists(output_dir)){
    #   dir.create(output_dir,
    #              recursive = TRUE)
    # }

  # Make DF

  max_fd <- data.frame(n_species =round((pct_iter*.01)*nrow(traits)),
                          FD = NA)


  # Do sampling

  for(f in 1:length(max_fd$n_species)){
    #print(f)

    spp_to_sample <- max_fd$n_species[f]

    #select species

    if(f == 1){

      greedy_fd_out <- GreedyFD_v2(Traits = traits,
                                   k = spp_to_sample,
                                   starting_species = NULL,
                                   penal = T,
                                   deter = T,
                                   PenalK = PenalK,
                                   PenalY =  PenalY)

    }

    if(f > 1 & spp_to_sample < nrow(traits)){

      greedy_fd_out <- GreedyFD_v2(Traits = traits,
                                   k = spp_to_sample,
                                   starting_species = greedy_fd_out,
                                   penal = T,
                                   deter = T,
                                   PenalK = PenalK,
                                   PenalY =  PenalY)

    }


    if(f > 1 & spp_to_sample == nrow(traits)){

      greedy_fd_out <- rownames(traits)

    }

    max_fd$FD[f] <- robust_convhulln(matrix = traits[greedy_fd_out,])

  } #End F loop


  # Write output

  if(!is.null(base_file_name)){
    arrow::write_parquet(x = max_fd,
                         sink = file.path(output_dir,
                                          paste(base_file_name,".gz.parquet",
                                                sep = ""))
    )
  }

  return(max_fd)

}

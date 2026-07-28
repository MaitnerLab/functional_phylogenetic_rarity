#' @param traits: columns are traits, species are rownames
random_fd_curve <- function(traits,
                            output_dir,
                            base_file_name,
                            pct_iter = seq(10,100,10)){


  # Make output dir if needed

  if(!dir.exists(output_dir)){
    dir.create(output_dir,recursive = TRUE)
  }

  # Make DF

  random_fd <- data.frame(n_species =round((pct_iter*.01)*nrow(traits)),
                          FD = NA)

  # Do sampling

  for(f in 1:length(random_fd$n_species)){
    #print(f)


    # sample species

    if(f == 1){

      sampled_species <- sample(x = rownames(traits),
                                size = random_fd$n_species[f],
                                replace = FALSE)

    }else{

      spp_to_sample <- setdiff(rownames(traits),sampled_species)
      n_spp_to_sample <- random_fd$n_species[f]-random_fd$n_species[f-1]

      sampled_species <- c(sampled_species,
                           sample(x = spp_to_sample,
                                  size = n_spp_to_sample,
                                  replace = FALSE))

    }


    # calc FD

    random_fd$FD[f] <- robust_convhulln(matrix = traits[sampled_species,])

  } #End F loop


  # Write output

  if(!is.null(base_file_name)){
    arrow::write_parquet(x = random_fd,
                         sink = file.path(output_dir,
                                          paste(base_file_name,".gz.parquet",
                                                sep = ""))
    )
  }

  return(random_fd)

}

library(DescTools)

get_aucs <- function(parquet_filenames){

  for(i in 1:length(parquet_filenames)){


    filename_i <- parquet_filenames[i]
    basename_i <- basename(filename_i)
    iteration <- readr::parse_number(basename_i)

    data_i <- open_dataset(sources = filename_i) |> collect()

    auc_i <- DescTools::AUC(x = data_i[,1,drop=TRUE],
                            y = data_i[,2,drop=TRUE])


    out_i <- data.frame(filename = filename_i,
                        basename = basename_i,
                        iteration = iteration,
                        AUC = auc_i)

    if(i == 1){
      out <- out_i
    }else{
      out <- bind_rows(out,out_i)

    }

  }# i loop

  out <- out |> arrange(iteration)

  return(out)

} #fx end

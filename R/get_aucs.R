# Compute the area under each accumulation curve (one AUC per parquet file).
# Uses explicit namespacing (arrow::, DescTools::, readr::) so it does not depend on
# dplyr/arrow being attached to the search path in the calling session.

get_aucs <- function(parquet_filenames){

  out <- NULL

  for(i in 1:length(parquet_filenames)){

    filename_i <- parquet_filenames[i]
    basename_i <- basename(filename_i)
    iteration  <- readr::parse_number(basename_i)

    # a single parquet reads straight to a data frame - no open_dataset()/collect() needed
    data_i <- as.data.frame(arrow::read_parquet(filename_i))

    auc_i <- DescTools::AUC(x = data_i[[1]],
                            y = data_i[[2]])

    out_i <- data.frame(filename  = filename_i,
                        basename  = basename_i,
                        iteration = iteration,
                        AUC       = auc_i)

    out <- rbind(out, out_i)

  }# i loop

  out <- out[order(out$iteration), , drop = FALSE]
  rownames(out) <- NULL

  return(out)

} #fx end

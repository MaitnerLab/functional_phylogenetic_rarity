# Compute the area under each accumulation curve (one AUC per parquet file).
# Base-R trapezoidal integration (no DescTools/dplyr dependency), so it runs in any session.

# trapezoidal area under (x, y); x need not be pre-sorted. NAs in y are dropped.
.trapz_auc <- function(x, y){
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]
  if(length(x) < 2) return(NA_real_)
  o <- order(x); x <- x[o]; y <- y[o]
  sum(diff(x) * (y[-1] + y[-length(y)]) / 2)
}

get_aucs <- function(parquet_filenames){

  out <- NULL

  for(i in 1:length(parquet_filenames)){

    filename_i <- parquet_filenames[i]
    basename_i <- basename(filename_i)
    iteration  <- readr::parse_number(basename_i)

    # a single parquet reads straight to a data frame - no open_dataset()/collect() needed
    data_i <- as.data.frame(arrow::read_parquet(filename_i))

    auc_i <- .trapz_auc(x = data_i[[1]],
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

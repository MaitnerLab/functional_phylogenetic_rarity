
format_for_euler <- function(cell_by_hotspot,percentage = FALSE){

  # First, build list of possible combinations

    possible_combos <- NULL

    for(i in 1:length(cell_by_hotspot)){

      # Make all possible combinations

        combos_i <- data.frame(combo = combn(x = colnames(cell_by_hotspot),
                          m = i) %>%
          t() %>%
          as.data.frame() %>%
          apply(MARGIN = 1,FUN = function(x){paste(x,collapse = "&")}),
          value = NA)


        # Calculate the overlap

          combos_i$value <- apply(X = combos_i,
                MARGIN = 1,
                FUN = function(x){

                    focal_combo <- x[1] %>%
                      strsplit(split = "&") %>%
                      unlist()

                    focal_data  <- cell_by_hotspot[focal_combo]

                    return(length(which(rowSums(focal_data) == ncol(focal_data) &
                                          rowSums(focal_data) == rowSums(cell_by_hotspot))))

                })

        # Bind output

          possible_combos <- bind_rows(possible_combos, combos_i)



    }

  # format as named number

    combo_out <- possible_combos$value
    names(combo_out) <- possible_combos$combo

  # Convert to percentage if needed

    if(percentage){

      combo_out <- (combo_out/max(colSums(cell_by_hotspot)))*100

    }

  # return

    return(combo_out)


}#end fx

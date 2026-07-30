#Code from Mazel et al. 2018, modified to deal with bug that occurs when using a trait matrix that is also an array
#' @param k Number of species to select
#' @param Traits trait matrix. Rownames should be species, colnames traits
#' @param starting_species Species that should be considered already part of the solution
#' @param D Optional precomputed species x species distance matrix (as.matrix(dist(Traits))).
#'   Supplying it avoids recomputing the distance matrix on every call, which matters when
#'   GreedyFD_v2 is run repeatedly (e.g. across many penalty parameter pairs).
#' @param verbose If TRUE, print selection progress (useful for debugging, noisy otherwise)
GreedyFD_v2 <- function(Traits,
                        k,
                        starting_species = NULL,
                        tol = 1e-08,
                        penal = TRUE,
                        deter = TRUE,
                        PenalK = 1,
                        PenalY = 1,
                        D = NULL,
                        verbose = FALSE){

  if(is.null(D)){ D <- as.matrix( dist(Traits)) }

  #1. Initialize first species

      if(is.null(starting_species)){

        set1=arrayInd(which(abs(c(D)-max(D))<tol),dim(D)) #list of pairs
        set1=set1[sample(x=1:dim(set1)[1],1),] #randomly choose one
        set=colnames(D)[set1]
        c=2

      }else{

        set <- starting_species
        c <- length(starting_species)

      }#end initilization

  #2. Loop

    if(verbose){ print(c(PenalK,PenalY)) }

  # For the (usual) multi-trait matrix case, maintain the minimum distance from every
  # species to the current set INCREMENTALLY, rather than recomputing apply(D[set,],2,min)
  # from scratch at every step. This is algebraically identical (min is associative) but
  # turns an O(|set| * n) per-step scan into an O(n) update, the main speed-up here.

  is_matrix_case <- !all(class(Traits) == 'numeric')

  if(is_matrix_case && penal){
    min_to_set <- apply(D[set, , drop = FALSE], 2, min)
  }

  while (c<k){

    if (!is_matrix_case) {

        antiset <- names(Traits)[!names(Traits) %in% set]
        dd <- abs(mean(Traits[set])-Traits[antiset])

      }else{
        antiset = rownames(Traits)[!rownames(Traits) %in% set]

        # Euclidean distance from each remaining species to the current set's centroid,
        # vectorised (equivalent to apply(Traits[antiset,],1,distPointtoCenter,center)).
        center <- colMeans(Traits[set, , drop = FALSE])
        diffs  <- sweep(Traits[antiset, , drop = FALSE], 2, center, "-")
        dd     <- sqrt(rowSums(diffs * diffs))

      # penalisation for neighbouring of species already in the set
      if (penal==T)
      {
        #print(paste('Penalizing',c,sep='_'))
        # Mindists is maintained incrementally (see above); equals apply(D[set,antiset],2,min)
        dd = dd - PenalK*exp(-PenalY*min_to_set[antiset])
      }
      } #end else

    # deterministic
    if (deter==T){newSP=names(dd)[dd==max(dd)]}
    # probalistic
    if (deter==F){newSP=sample(names(dd),size=1,prob=dd^2)}

    newSP=sample(newSP,1) #randomly select 1
    set=c(set,newSP)
    c=c+1

    # update the running minimum distance to the set with the newly added species
    if(is_matrix_case && penal){
      min_to_set <- pmin(min_to_set, D[newSP, ])
    }

    if(verbose){ print(paste('#species=',c,'_over',k,sep='')) }
  }

  return(set)
}

#Code from Mazel et al. 2018, modified to deal with bug that occurs when using a trait matrix that is also an array
#' @param k Number of species to select
#' @param starting_species Species that should be considered already part of the solution
#' @param D Optional precomputed cophenetic (patristic) distance matrix, cophenetic(Tree).
#'   Supplying it avoids recomputing cophenetic() on every call, which matters when
#'   GreedyMMD_v2 is called repeatedly across accumulation steps.
#' @param verbose If TRUE, print selection progress (useful for debugging, noisy otherwise)
GreedyMMD_v2 <- function(Tree,
                         k,
                         starting_species = NULL,
                         tol = 1e-08,
                         D = NULL,
                         verbose = FALSE){

  if(is.null(D)){ D = cophenetic(Tree) }

  #1. Initialize 2 first species

  if(is.null(starting_species)){

    #set1=arrayInd(which.max(D),dim(D))[1:2]
    set1=arrayInd(which(abs(c(D)-max(D))<tol),dim(D)) #list of pairs
    set1=set1[sample(x=1:dim(set1)[1],1),] #randomly choose one
    set=colnames(D)[set1]
    c=2

  }else{

    set <- starting_species
    c <- length(starting_species)

  }#end initilization

  # Maintain the minimum distance from every species to the current set INCREMENTALLY,
  # rather than recomputing apply(D[set,],2,min) from scratch each step. Equivalent
  # (min is associative) but turns an O(|set| * n) per-step scan into an O(n) update.
  # Species already in the set have min distance 0 (D[m,m] = 0), so they are never the
  # max and are not re-selected, matching the original behaviour.

  min_to_set <- apply(D[set, , drop = FALSE], 2, min)

  #2. Loop
  while (c<k){

    #print(c)
    set2 <- names(min_to_set)[abs(min_to_set - max(min_to_set)) < tol] #find all other sp that would maximise PD
    newSP <- sample(set2, 1) #randomly select 1
    set <- c(set, newSP)
    c <- c+1
    min_to_set <- pmin(min_to_set, D[newSP, ]) #update running minimum with the new species
    if(verbose){ print(paste('#species=',c,'_over',k,sep='')) }

  }

  return(set)

}

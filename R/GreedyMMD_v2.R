#Code from Mazel et al. 2018, modified to deal with bug that occurs when using a trait matrix that is also an array
#' @param k Number of species to select
#' @param starting_species Species that should be considered already part of the solution
#' @param verbose If TRUE, print selection progress (useful for debugging, noisy otherwise)
GreedyMMD_v2 <- function(Tree,
                         k,
                         starting_species = NULL,
                         tol = 1e-08,
                         verbose = FALSE){

  D = cophenetic(Tree)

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

  #2. Loop
  while (c<k){

    #print(c)
    MinDist <- apply(D[set,],2,min)
    #set=c(set,names(MinDist)[(MinDist==max(MinDist))][1])
    set2 <- names(MinDist)[abs(MinDist-max(MinDist))<tol] #find all other sp that would maximise PD
    set <- c(set,sample(set2,1)) #randomly select 1
    c <- c+1
    if(verbose){ print(paste('#species=',c,'_over',k,sep='')) }

  }

  return(set)

}

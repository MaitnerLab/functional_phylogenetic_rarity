#Code from Mazel et al. 2018, modified to deal with bug that occurs when using a trait matrix that is also an array
#' @param k Number of species to select
#' @param Traits trait matrix. Rownames should be species, colnames traits
#' @param starting_species Species that should be considered already part of the solution
GreedyFD_v2 <- function(Traits,
                        k,
                        starting_species = NULL,
                        tol = 1e-08,
                        penal = TRUE,
                        deter = TRUE,
                        PenalK = 1,
                        PenalY = 1){

  D <- as.matrix( dist(Traits))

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

    print(c(PenalK,PenalY))

  while (c<k){

    if (all(class(Traits)=='numeric')) {

        antiset <- names(Traits)[!names(Traits) %in% set]
        dd <- abs(mean(Traits[set])-Traits[antiset])

      }else{
        antiset=rownames(Traits)[!rownames(Traits) %in% set]
        dd=apply(Traits[antiset,],1,distPointtoCenter,apply(Traits[set,],2,mean))

      # penalisation for neighbouring of species already in the set
      if (penal==T)
      {
        #print(paste('Penalizing',c,sep='_'))
        # Mindists=sapply(antiset,GetMinDistfromSet,set=set,Traits=Traits)
        Mindists=apply(D[set,antiset],2,min)

        dd=dd-PenalK*exp(-PenalY*Mindists[names(dd)])
      }
      } #end else

    # deterministic
    if (deter==T){newSP=names(dd)[dd==max(dd)]}
    # probalistic
    if (deter==F){newSP=sample(names(dd),size=1,prob=dd^2)}

    newSP=sample(newSP,1) #randomly select 1
    set=c(set,newSP)
    c=c+1
    print(paste('#species=',c,'_over',k,sep=''))
  }

  return(set)
}

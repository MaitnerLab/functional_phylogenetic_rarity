#Calculate AUC
# May be possible to omit this function.

calc_auc <- function(pdfd_curves){

  out <- matrix(nrow = length(unique(pdfd_curves$rep)),ncol = 2 )
  out <- as.data.frame(out)
  colnames(out)<- c("rep","auc")
  out$rep <- unique(pdfd_curves$rep)

  for(r in unique(out$rep)){

    auc_r<-0
    rep_r<-pdfd_curves[which(pdfd_curves$rep==r),]
    rep_r$FD[which(is.na(rep_r$FD))]<-0 #set NAs to zero for sake of calculating AUC

    for(n in rep_r$n_species){

      #calc area between n and n-1, add to running total

      #if first point is not zero, just assume 0 0 origin and triangular AUC
      if(n==min(rep_r$n_species) & n>=ncol(traits)){

        auc_r <- auc_r+ (n*rep_r$FD[which(rep_r$n_species==n)]*.5)



      }else{
        auc_r <- auc_r + #previous bits of auc
          ((n - rep_r$n_species[which(rep_r$n_species==n)-1]) *rep_r$FD[which(rep_r$n_species==n)-1]) + #main bit
          (0.5* (n-rep_r$n_species[which(rep_r$n_species==n)-1]) * abs((rep_r$FD[which(rep_r$n_species==n)]-rep_r$FD[which(rep_r$n_species==n)-1]))) #triangle bit
      }

    }#n

    out$auc[r] <- auc_r

  }# r loop
  return(out)

}#fx

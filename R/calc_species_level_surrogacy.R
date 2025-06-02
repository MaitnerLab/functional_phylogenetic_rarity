#' @param traits


library(FD)
library(parallel)
library(foreach)
library(doParallel)
library(ape)

global_list_pca <- readRDS(file = "C:/Users/Brian Maitner/Desktop/current_projects/Trait_branches/data/global_list_ttol.rds")


traits <- global_list_pca$traits_recon
time_phy <- global_list_pca$time_phylo
#Tree <- time_phy
trait_phy <- global_list_pca$trait_phylo

species_pd_surrogacy_output <-
           calc_species_level_surrogacy(n_random_fd = 100,
                                        n_max_pd_fd = 100,
                                        traits = traits,
                                        time_phy = time_phy,
                                        trait_phy = trait_phy,
                                        random_fd_file = "ms_output/surrogacy/random_fd",
                                        max_pd_time_file = "ms_output/surrogacy/max_pd_time",
                                        max_pd_trait_file = "ms_output/surrogacy/max_pd_trait",
                                        max_fd_file =  "ms_output/surrogacy/max_fd",
                                        pct_iter = c(10,20,30,40,50,60,70,80,90,100)            )


pd_surrogacy_output$surrogacy_scores
saveRDS(object = pd_surrogacy_output,file = "ms_output/surrogacy/surrogacy_output.RDS",)


#####################

calc_species_level_surrogacy <- function(n_random_fd=100,
                              n_max_pd_fd=100 ,
                              traits,
                              time_phy,
                              trait_phy,
                              random_fd_file=NULL,
                              max_pd_time_file=NULL,
                              max_pd_trait_file=NULL,
                              max_fd_file=NULL,
                              pct_iter=c(10,20,30,40,50,60,70,80,90,100)){

  # source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")


  #internal functions



  # robust_convhulln<-function(matrix){
  #
  #   tryCatch(expr = geometry::convhulln(p = matrix,options = "FA")$vol,
  #            warning = function(w){print("something broke")},
  #            error = function(e) {0 }
  #   )
  # }




#
#   #functon to randomly draw species and calc FD
#
#
#   random_fd_curve <- function(traits,rep_number,file_name=NULL,pct_iter=pct_iter){
#
#     random_fd <- matrix(nrow = length(pct_iter),ncol = 3)
#     random_fd <- as.data.frame(random_fd)
#     colnames(random_fd) <- c("n_species","rep","FD")
#     random_fd$n_species <-  round((pct_iter*.01)*nrow(traits))
#     random_fd$rep <- rep_number
#
#
#     for(f in random_fd$n_species){
#       #print(f)
#
#       random_fd$FD[which(random_fd$n_species==f)] <- robust_convhulln(matrix = traits[sample(x = 1:nrow(traits),size = f,replace = F),])
#
#     }
#
#
#     if(!is.null(file_name)){saveRDS(object = random_fd,file =   paste(file_name,rep_number,".RDS",sep = "")  )}
#
#     return(random_fd)
#
#   }
#



  ###################################




#
#   maximum_fd_curve <- function(traits,rep_number,PenalK,PenalY,file_name=NULL, pct_iter=pct_iter){
#
#     source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")
#
#
#
#     max_fd <- matrix(nrow = length(pct_iter),ncol = 3)
#     max_fd <- as.data.frame(max_fd)
#     colnames(max_fd) <- c("n_species","rep","FD")
#     max_fd$n_species <-  round((pct_iter*.01)*nrow(traits))
#     max_fd$rep <- rep_number
#
#
#     for(f in max_fd$n_species){
#       #print(f)
#
#       #select species
#       #greedyfd breaks when given k = all species, so ifelse workaround here
#       if(f == nrow(traits)){
#         greedy_fd_out <- rownames(traits)
#       }else{  greedy_fd_out <- GreedyFD(Traits = traits, k = f,penal = T,deter = T,PenalK = PenalK,PenalY =   PenalY) }
#
#       try(max_fd$FD[which(max_fd$n_species==f)] <- robust_convhulln(matrix = traits[which(rownames(traits) %in% greedy_fd_out),]) )
#
#     }
#
#     if(!is.null(file_name)){saveRDS(object = max_fd,file =   paste(file_name,rep_number,".RDS",sep = "")  )}
#     return(max_fd)
#
#   }
#




  ######################################

  #3, calculate PD max

  # maximum_pd_curve <- function(tree, traits, rep_number,file_name=NULL,pct_iter){
  #   source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")
  #
  #   robust_convhulln<-function(matrix){
  #
  #     tryCatch(expr = geometry::convhulln(p = matrix,options = "FA")$vol,
  #              warning = function(w){print("something broke")},
  #              error = function(e) {0 }
  #     )
  #   }
  #
  #
  #   max_pd <- matrix(nrow = length(pct_iter),ncol = 3)
  #   max_pd <- as.data.frame(max_pd)
  #   colnames(max_pd) <- c("n_species","rep","FD")
  #   max_pd$n_species <-  round((pct_iter*.01)*nrow(traits))
  #   max_pd$rep <- rep_number
  #
  #   for(f in max_pd$n_species){
  #     #print(f)
  #
  #     #select species
  #     #greedyfd breaks when given k = all species, so ifelse workaround here
  #     if(f == nrow(traits)){
  #       greedy_mmd_out <- tree$tip.label
  #     }else{  greedy_mmd_out <- GreedyMMD(Tree = tree,k = f  ) }
  #
  #     try(max_pd$FD[which(max_pd$n_species==f)] <- robust_convhulln(matrix = traits[which(rownames(traits) %in% greedy_mmd_out),]) )
  #     #max_pd$FD[which(max_pd$n_species==f)]<-length(greedy_mmd_out)
  #
  #
  #   }
  #
  #   if(!is.null(file_name)){saveRDS(object = max_pd,file =   paste(file_name,rep_number,".RDS",sep = "")  )}
  #
  #   return(max_pd)
  #
  # }

  #################################


  #Calculate AUC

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





  cl <- makePSOCKcluster( detectCores()-1 )
  registerDoParallel(cl)

  #1, calculate FD accumulation using random draws

  random_fd_curves  <- foreach(i=1:n_random_fd,
                               .combine = rbind) %dopar% {

    source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")

    random_fd_curve(traits = traits,
                    rep_number = i,
                    pct_iter = pct_iter,
                    file_name = random_fd_file)

  }

  #pick parms following Mazel et al. 2018
  sample_parms <- matrix(data = rnorm(n = 2*n_max_pd_fd,
                                      mean = 1,
                                      sd = .5),
                         nrow = n_max_pd_fd,
                         ncol = 2)

  #2, calculate FD maximum accumulation
  max_fd_curves  <- foreach( i = 1:nrow(sample_parms),
                             .combine = rbind) %dopar% {

    maximum_fd_curve(traits=traits,
                     rep_number = i,
                     PenalK = sample_parms[i,1],
                     PenalY = sample_parms[i,2],
                     file_name = max_fd_file,
                     pct_iter = pct_iter)

  }

  #3, calculate PDtime max

  max_pd_time_curves  <- foreach( i = 1:nrow(sample_parms),
                                  .combine = rbind,
                                  .packages = "ape") %dopar% {

    maximum_pd_curve(tree = time_phy,
                     traits=traits,
                     rep_number = i,
                     file_name = max_pd_time_file,
                     pct_iter = pct_iter)

  }

  #4 calculate PDtraits max

  max_pd_trait_curves  <- foreach( i = 1:nrow(sample_parms),.combine = rbind,.packages = "ape") %dopar% {

    maximum_pd_curve(tree = trait_phy,
                     traits=traits,
                     rep_number = i,
                     file_name = max_pd_trait_file,
                     pct_iter = pct_iter)

  }

  #5 calculate AUCs

  #a) random FD
  random_aucs <- calc_auc(pdfd_curves = random_fd_curves)

  #b) max FD
  max_fd_aucs <- calc_auc(pdfd_curves = max_fd_curves)

  #c) max PD time

  max_pd_time_aucs <- calc_auc(pdfd_curves = max_pd_time_curves)

  #d) max PD traits

  max_pd_trait_aucs <- calc_auc(pdfd_curves = max_pd_trait_curves)


  #6 Calculate surrogacy

  mean_random_auc <- mean(random_aucs$auc)

  max_fd_auc <- max(max_fd_aucs$auc)

  max_pd_time_auc <- max(max_pd_time_aucs$auc)

  max_pd_trait_auc <- max(max_pd_trait_aucs$auc)


  surrogacy_time_for_fd <- (max_pd_time_auc - mean_random_auc) / (max_fd_auc - mean_random_auc)
  surrogacy_trait_for_fd <- (max_pd_trait_auc - mean_random_auc) / (max_fd_auc - mean_random_auc)

  out_surrogacy <- as.data.frame(cbind(surrogacy_time_for_fd,surrogacy_trait_for_fd))
  out<-list()
  out[[1]]<-out_surrogacy
  out[[2]]<-random_aucs
  out[[3]]<-max_fd_aucs
  out[[4]]<-max_pd_time_aucs
  out[[5]]<-max_pd_trait_aucs
  names(out)<-c("surrogacy_scores","random_aucs","max_fd_aucs","max_pd_time_aucs","max_pd_trait_aucs")

  #7 cleanup
  stopCluster(cl)
  return(out)


}


#########################################







library(phytools)
library(dplyr)
library(funrar)
library(traittree)
library(tidyverse)
#' @param sigma Adds variation to branch evolutionary rates by treating evolutionary rate as a trait that is simulated with ancestral state 0 and sigma.
#' @param n_traits_measured Total number of traits to use. This simulation assumes complete sampling (n_traits_measured = total number of traits)
simulate_correlations_varying_trait_coverage <- function(coverage_vector = seq(from = 0,
                                                                               to = 100,
                                                                               by = 10),
                                                         tree,
                                                         traits_complete,
                                                         seed = NULL){



  # Make output

  output_corr <- NULL
  output_raw <- NULL

    for(m in coverage_vector){

      if(!is.null(seed)){set.seed(seed)}

      #m <- coverage_vector[1]

      message(m, "% measured")

      #sample traits

        traits_m <- traits_complete %>% as.matrix()


        traits_m[sample(x = 1:length(traits_m),
                        size = (1-(m/100))*length(traits_m),
                        replace = FALSE)] <- NA

        traits_m <- as.data.frame(traits_m)

      # make dummy distance matrix for funrar

      com_i <- data.frame(species=rownames(traits_m),
                          community = replicate(n = length(tree$tip.label),1))



      trait_dist_full <- compute_dist_matrix(traits_table = traits_complete,
                                             metric = "euclidean",
                                             center = FALSE,
                                             scale = FALSE)

      trait_dist_sampled <- compute_dist_matrix(traits_table = traits_m,
                                                metric = "euclidean",
                                                center = FALSE,
                                                scale = FALSE)

      #fu

      fu_all <- uniqueness_tidy(dist_matrix = trait_dist_full,
                                com_df = com_i,
                                sp_col = "species")


      fu_sampled <- uniqueness_tidy(dist_matrix = trait_dist_sampled,
                                    com_df = com_i,
                                    sp_col = "species") %>%
        suppressWarnings() #suppressing messages in funrar due to incomplete data

      # full_fd

      fd_all <- distinctiveness_global(dist_obj = trait_dist_full)


      # fd_sampled <- distinctiveness_global(dist_obj = trait_dist_sampled)

      fd_sampled <-   tryCatch(distinctiveness_global(dist_obj = trait_dist_sampled),
                               error = function(e){e})

      if(inherits(fd_sampled,"error")){

        fd_sampled$global_di <- NA


      }

      # phy dist time

      ed_time <- caper::ed.calc(cm = tree,
                                polytomy.cf = "none") %>%
        suppressWarnings() #yes caper, I know you're converting it. that's the idea

      # phy dist trait

        trait_tree_i  <- traittree::scale_branches_multidimensional(tree = tree,
                                                                    traits = traits_m %>%
                                                                      #round(digits = digits_to_round) %>% #needed to prevent issues with scientific notation being converted to character and causing an error
                                                                      rownames_to_column("species")
                                                                    )


      ed_trait <- caper::ed.calc(cm = trait_tree_i,
                                 polytomy.cf = "none") %>%
        suppressWarnings()

      # get mpd

      trait_tree_dist_i <- cophenetic.phylo(trait_tree_i)
      time_tree_dist_i <- cophenetic.phylo(tree)

      trait_mpd <- apply(X = trait_tree_dist_i,
                         MARGIN = 1,
                         FUN = function(x){mean(x[x!=0])})

      time_mpd <- apply(X = time_tree_dist_i,
                        MARGIN = 1,
                        FUN = function(x){mean(x[x!=0])})

      # get nnd

      trait_nnd <- apply(X = trait_tree_dist_i,
                         MARGIN = 1,
                         FUN = function(x){min(x[x!=0])})

      time_nnd <- apply(X = time_tree_dist_i,
                        MARGIN = 1,
                        FUN = function(x){min(x[x!=0])})



      corr_data_im <- data.frame(species = fu_all$species,
                                 fu_all = fu_all$Ui,
                                 fu_sampled = fu_sampled$Ui,
                                 fd_all = fd_all$global_di,
                                 fd_sampled = fd_sampled$global_di,
                                 ed_time = ed_time$spp$ED,
                                 ed_trait = ed_trait$spp$ED,
                                 mpd_time = time_mpd,
                                 mpd_trait = trait_mpd,
                                 nnd_time = time_nnd,
                                 nnd_trait = trait_nnd)

      if(all(corr_data_im$species == rownames(corr_data_im))){
        corr_data_im <- corr_data_im %>%
          dplyr::select(-species)

      }else(stop("rowname error"))


      cor_im <- cor(corr_data_im) %>%
        as.data.frame() %>%
        rownames_to_column()%>%
        rename(var1 = rowname)%>%
        pivot_longer(2:ncol(.),names_to = "var2")

      cor_im <- cor_im %>%
        mutate(trait_coverage_pct = m)

      output_corr <- bind_rows(output_corr,cor_im)

      corr_data_im <- corr_data_im %>%
        mutate(trait_coverage_pct = m)

      rownames(corr_data_im) <- NULL

      output_raw <- bind_rows(output_raw,corr_data_im)

    }#mloop


  output <- list(correlations = output_corr,
                 raw = output_raw)

  return(output)

}# end fx

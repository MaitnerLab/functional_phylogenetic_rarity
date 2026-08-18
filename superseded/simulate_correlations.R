library(phytools)
library(dplyr)
library(funrar)
library(traittree)
library(ape)
#' @param sigma Adds variation to branch evolutionary rates by treating evolutionary rate as a trait that is simulated with ancestral state 0 and sigma.

simulate_correlations <- function(max_measured = 10,
                                  n_trees = 10,
                                  n_tips = 100,
                                  n_years = 1000,
                                  seed = 2005,
                                  sigma = .001){



  # Make output

  output_corr <- NULL
  output_raw <- NULL

  if(!is.null(seed)){set.seed(seed)}

  # loop over trees

      for(i in 1:n_trees){

        message("Starting tree ",i," of ",n_trees)

        # simulate a tree

          tree_i <- pbtree(n = n_tips)

        #rescale the tree so the total amount of time represented is n_years

          tree_i$edge.length <- tree_i$edge.length*(n_years/mean(diag(vcv.phylo(tree_i))))


        # get rate heterogeneity


          node_rates_i <- rTraitCont(phy = tree_i,
                                    model = "BM",
                                    sigma = sigma,
                                    root.value = .1,
                                    ancestor = TRUE)

          edges_i <- tree_i$edge

          # Per-branch evolutionary rate = midpoint of its parent and child node rates (the
          # rate-as-a-trait BM process averaged along the branch). NOTE: the previous code used
          # mean(a, b), but mean()'s 2nd argument is `trim`, so it silently returned a (the
          # parent node rate) only.
          branch_rates_i <- (node_rates_i[edges_i[, 1]] + node_rates_i[edges_i[, 2]]) / 2

          # Encode rate heterogeneity as a rate-scaled tree, so per-branch BM variance =
          # rate^2 * length. Multiplying element-wise with tree_i$edge.length keeps rates
          # aligned to their branches, and simulating with a SCALAR sigma avoids rTraitCont
          # re-indexing a per-branch sigma vector into postorder order (pbtree edge order !=
          # postorder), which previously scrambled the rates across branches.
          tree_rate_scaled_i <- tree_i
          tree_rate_scaled_i$edge.length <- branch_rates_i^2 * tree_i$edge.length

          rm(edges_i,node_rates_i)

        # make measured traits

          traits_measured <- NULL

          for(j in 1:max_measured){

            trait_j <- rTraitCont(phy = tree_rate_scaled_i,
                                  model = "BM",
                                  sigma = 1)

            traits_measured <- cbind(traits_measured,trait_j)

          }

          traits_measured <- as.data.frame(traits_measured)
          colnames(traits_measured) <- paste("m",1:max_measured,sep = "")
          species <- as.character(tree_i$tip.label)
          rownames(traits_measured) <- species


      # Combine the trait files

        combined_data_i <- bind_cols(traits_measured)


      # iterate output

        for(m in 1:max_measured){

            message(m, " measured")

            #sample traits

            traits_m <- traits_measured[sample(x = 1:max_measured,
                   size = m,replace = FALSE)]


            # To calc:
              # full fu (cont and categorical)
              # sampled fu (continuous)
              # full
              # sampled fd
              #
              # ed
              # ed
              # phy dist time
              # phy dist trait
              #mpd time/trait
              #nnd time/trait




            # full_fu

                # make dummy distance matrix for funrar

                  com_i <- data.frame(species=rownames(combined_data_i),
                                      community = replicate(n = n_tips,1))



            trait_dist_full <- compute_dist_matrix(traits_table = combined_data_i,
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
                                            sp_col = "species")


            # full_fd

              fd_all <- distinctiveness_global(dist_obj = trait_dist_full)

              fd_sampled <- distinctiveness_global(dist_obj = trait_dist_sampled)


            # phy dist time

              ed_time <- caper::ed.calc(cm = tree_i,
                                        polytomy.cf = "none")


            # phy dist trait

            trait_tree_i  <- traittree::scale_branches_multidimensional(tree = tree_i,
                                                         traits = traits_m %>%
                                                           #round(digits = digits_to_round) %>% #needed to prevent issues with scientific notation being converted to character and causing an error
                                                           rownames_to_column("species")
                                                           )



            ed_trait <- caper::ed.calc(cm = trait_tree_i,
                                       polytomy.cf = "none")

            # get mpd

              trait_tree_dist_i <- cophenetic.phylo(trait_tree_i)
              time_tree_dist_i <- cophenetic.phylo(tree_i)

              trait_mpd <- apply(X = trait_tree_dist_i,
                    MARGIN = 1,
                    FUN = function(x){mean(x[x!=0])})

              time_mpd <- apply(X = time_tree_dist_i,
                                 MARGIN = 1,
                                 FUN = function(x){mean(x[x!=0])})

            # get NND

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
                                        nnd_trait = trait_nnd
                                       )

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
              mutate(tree = i,
                     n_traits_measured = m,
                     sigma = sigma)

            output_corr <- bind_rows(output_corr,cor_im)

            corr_data_im <- corr_data_im %>%
              mutate(tree = i,
                     n_traits_measured = m,
                     sigma = sigma)

            rownames(corr_data_im) <- NULL

            output_raw <- bind_rows(output_raw,corr_data_im)

        }#mloop



      }# end tree loop

  output <- list(correlations = output_corr,
       raw = output_raw)

return(output)

}# end fx

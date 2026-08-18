library(phytools)
library(dplyr)
library(funrar)
library(traittree)
library(ape)
library(mvMORPH)

#' Simulate trait/phylo rarity correlations under alternative models of evolution
#'
#' Robustness companion to simulate_correlations(): the metric block (functional
#' uniqueness/distinctiveness; ED/MPD/NND on time- and trait-scaled trees; their correlations)
#' is IDENTICAL; only the trait-generating process is swapped by `model`. Each model is a
#' Gaussian process on the tree, i.e. BM on a model-transformed tree, so the same
#' E[d^2] = m * (rate-scaled patristic distance) logic applies (see simulation_theory.md).
#'
#' @param model One of "BMvar" (variable-rate BM, the baseline), "lognormal" (lognormal relaxed
#'   clock: log-rate ~ BM, strictly positive rates), "OU" (Ornstein-Uhlenbeck, single optimum),
#'   "EB" (Early Burst / ACDC), "Brownie" (a single fast-rate clade vs a slow background).
#' @param param The model's heterogeneity parameter. Clock/BM limit is param = 0 for
#'   BMvar/lognormal/OU/EB and param = 1 for Brownie. Semantics:
#'   BMvar = per-time SD of the rate-as-a-trait BM; lognormal = TOTAL SD of log-rate over the
#'   tree depth; OU = alpha (pull strength; half-life = ln2/alpha); EB = beta (rate-decay, < 0
#'   decelerates); Brownie = variance multiplier of the fast clade.
#' @param max_measured Number of traits to simulate (the trait pool P).
#' @param n_trees,n_tips,n_years,seed As in simulate_correlations().
simulate_correlations_model <- function(model = c("BMvar","lognormal","OU","EB","Brownie"),
                                        param = 0,
                                        max_measured = 10,
                                        n_trees = 10,
                                        n_tips = 100,
                                        n_years = 1000,
                                        seed = 2005){

  model <- match.arg(model)

  # ---- trait generator: returns a tips x P data.frame, rownames = tip labels ----
  generate_traits <- function(tree, model, param, P){
    n <- length(tree$tip.label); e <- tree$edge; L <- tree$edge.length
    depth <- max(node.depth.edgelength(tree))

    if(model == "BMvar"){
      nr <- rTraitCont(tree, "BM", sigma = param, root.value = .1, ancestor = TRUE)
      br <- (nr[e[,1]] + nr[e[,2]]) / 2
      ts <- tree; ts$edge.length <- as.numeric(br^2 * L)
      X <- replicate(P, rTraitCont(ts, "BM", sigma = 1))

    } else if(model == "lognormal"){
      sBM <- if(param == 0) 0 else param / sqrt(depth)   # param = total log-rate SD over depth
      lr <- rTraitCont(tree, "BM", sigma = sBM, root.value = log(.1), ancestor = TRUE)
      nr <- exp(lr); br <- (nr[e[,1]] + nr[e[,2]]) / 2
      ts <- tree; ts$edge.length <- as.numeric(br^2 * L)
      X <- replicate(P, rTraitCont(ts, "BM", sigma = 1))

    } else if(model == "OU"){
      a <- max(param, 1e-8)                              # alpha (param=0 -> ~BM)
      X <- mvSIM(tree, nsim = P, model = "OU1", param = list(sigma = 1, alpha = a, theta = 0))

    } else if(model == "EB"){
      X <- mvSIM(tree, nsim = P, model = "EB", param = list(sigma = 1, beta = param))

    } else if(model == "Brownie"){
      cand  <- (n + 2):(n + tree$Nnode)                  # internal nodes, excl. root
      sizes <- sapply(cand, function(nd) length(phangorn::Descendants(tree, nd, "tips")[[1]]))
      nd    <- cand[which.min(abs(sizes - round(0.3 * n)))]   # a clade ~30% of tips
      desc  <- c(nd, phangorn::Descendants(tree, nd, "all")[[1]])
      mult  <- ifelse(e[,2] %in% desc, param, 1)         # fast clade x param
      ts <- tree; ts$edge.length <- L * mult
      X <- replicate(P, rTraitCont(ts, "BM", sigma = 1))
    }

    X <- as.matrix(X)
    if(!is.null(rownames(X)) && all(tree$tip.label %in% rownames(X))) X <- X[tree$tip.label, , drop = FALSE]
    X <- as.data.frame(X)
    colnames(X) <- paste0("m", 1:P); rownames(X) <- tree$tip.label
    X
  }

  output_corr <- NULL; output_raw <- NULL
  if(!is.null(seed)) set.seed(seed)

  for(i in 1:n_trees){
    message("Model ", model, " param ", param, " | tree ", i, " of ", n_trees)

    tree_i <- pbtree(n = n_tips)
    tree_i$edge.length <- tree_i$edge.length * (n_years / mean(diag(vcv.phylo(tree_i))))

    traits_measured <- generate_traits(tree_i, model, param, max_measured)
    combined_data_i <- traits_measured

    for(m in 1:max_measured){

      traits_m <- traits_measured[sample(1:max_measured, size = m, replace = FALSE)]

      com_i <- data.frame(species = rownames(combined_data_i), community = replicate(n_tips, 1))

      trait_dist_full    <- compute_dist_matrix(combined_data_i, metric = "euclidean", center = FALSE, scale = FALSE)
      trait_dist_sampled <- compute_dist_matrix(traits_m,        metric = "euclidean", center = FALSE, scale = FALSE)

      fu_all     <- uniqueness_tidy(dist_matrix = trait_dist_full,    com_df = com_i, sp_col = "species")
      fu_sampled <- uniqueness_tidy(dist_matrix = trait_dist_sampled, com_df = com_i, sp_col = "species")
      fd_all     <- distinctiveness_global(dist_obj = trait_dist_full)
      fd_sampled <- distinctiveness_global(dist_obj = trait_dist_sampled)

      ed_time <- caper::ed.calc(cm = tree_i, polytomy.cf = "none")

      trait_tree_i <- traittree::scale_branches_multidimensional(tree = tree_i,
                        traits = traits_m %>% rownames_to_column("species"))
      ed_trait <- caper::ed.calc(cm = trait_tree_i, polytomy.cf = "none")

      trait_tree_dist_i <- cophenetic.phylo(trait_tree_i)
      time_tree_dist_i  <- cophenetic.phylo(tree_i)
      trait_mpd <- apply(trait_tree_dist_i, 1, function(x) mean(x[x != 0]))
      time_mpd  <- apply(time_tree_dist_i,  1, function(x) mean(x[x != 0]))
      trait_nnd <- apply(trait_tree_dist_i, 1, function(x) min(x[x != 0]))
      time_nnd  <- apply(time_tree_dist_i,  1, function(x) min(x[x != 0]))

      corr_data_im <- data.frame(species = fu_all$species,
                                 fu_all = fu_all$Ui, fu_sampled = fu_sampled$Ui,
                                 fd_all = fd_all$global_di, fd_sampled = fd_sampled$global_di,
                                 ed_time = ed_time$spp$ED, ed_trait = ed_trait$spp$ED,
                                 mpd_time = time_mpd, mpd_trait = trait_mpd,
                                 nnd_time = time_nnd, nnd_trait = trait_nnd)

      if(all(corr_data_im$species == rownames(corr_data_im))){
        corr_data_im <- corr_data_im %>% dplyr::select(-species)
      } else stop("rowname error")

      cor_im <- cor(corr_data_im) %>% as.data.frame() %>% rownames_to_column() %>%
        rename(var1 = rowname) %>% pivot_longer(2:ncol(.), names_to = "var2") %>%
        mutate(tree = i, n_traits_measured = m, model = model, param = param)
      output_corr <- bind_rows(output_corr, cor_im)

      corr_data_im <- corr_data_im %>% mutate(tree = i, n_traits_measured = m, model = model, param = param)
      rownames(corr_data_im) <- NULL
      output_raw <- bind_rows(output_raw, corr_data_im)
    }
  }

  list(correlations = output_corr, raw = output_raw)
}

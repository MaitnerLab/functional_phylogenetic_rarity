# Area-based (site-level) surrogacy driver (script 12). DRAFT - wiring is complete but this
# has NOT been run against real data; prototype greedy_area_fd on one replicate first.
#
# Area analogue of calc_species_level_surrogacy(): the unit of selection is the grid cell.
# For each replicate it builds four cell orders and measures the FD (convex-hull volume of the
# accumulated species' traits) captured vs. fraction of AREA:
#   random_fd_area     - random cell order (floor)
#   max_fd_area        - greedy_area_fd  (FD ceiling)
#   max_pd_time_area   - greedy_area_pd on the time-scaled tree
#   max_pd_trait_area  - greedy_area_pd on the trait-scaled tree
# surrogacy = (AUC_maxPD - AUC_random)/(AUC_maxFD - AUC_random), for time and trait.
#
# The cell x species occurrence (cbs) is replicate-invariant (same species set / ranges), so
# it is built ONCE. Trees and (imputed) traits differ per replicate. All four orders start
# from the SAME locked-in cells, so methods are compared on their marginal (complementary)
# choices and the locked set's FD is a currently-protected baseline.
#
#' @param occurrence_folder Tidy occurrence parquet (species, cell, layer).
#' @param time_trees RDS path to a multiPhylo of time-scaled trees.
#' @param trait_tree_dir Directory of trait-scaled trees (one .tre per replicate).
#' @param trait_dir Directory of trait tables (one .rds per replicate).
#' @param output_base_dir Where the four curve sub-folders are written.
#' @param protected_cells Terra cell ids (e.g. protected_area_cells()$cell) to lock in first;
#'   mapped internally to positions in the cbs built here. NULL for from-scratch selection.
#' @param pct_iter_area Area fractions at which FD is evaluated (ascending).
#' @param max_area_frac Stop each greedy once this fraction of area is selected.
#' @param pca_variance If not NULL, reduce traits to this fraction of variance before the FD
#'   hull (unique-trait runs); NULL keeps raw traits (shared runs).
#' @param min_coverage Cell-coverage threshold for build_cbs().
#' @param n_reps Optional cap on replicates (numerically-first), as in the species-level fn.
#' @param ncores PSOCK workers (memory-bound; see script 11 notes).
#' @param overwrite Regenerate curve parquets that already exist.
#' @return list(aucs, surrogacy_scores, summary), mirroring calc_species_level_surrogacy().

library(parallel)
library(foreach)
library(doParallel)
library(ape)
library(arrow)

calc_area_level_surrogacy <- function(occurrence_folder,
                                      time_trees,
                                      trait_tree_dir,
                                      trait_dir,
                                      output_base_dir,
                                      protected_cells = NULL,
                                      pct_iter_area = c(0.01,0.02,0.05,0.1,0.2,0.3,0.4,0.5),
                                      max_area_frac = 0.5,
                                      pca_variance = NULL,
                                      min_coverage = 0.01,
                                      n_reps = NULL,
                                      ncores = 2,
                                      overwrite = FALSE){

  source("R/build_cbs.R")
  source("R/greedy_area_pd.R")
  source("R/greedy_area_fd.R")
  source("R/area_fd_curve.R")
  source("R/reduce_traits_pca.R")
  source("R/protected_area_cells.R") # for locked_cells_from_pa()
  source("R/get_aucs.R")

  # --- files / replicate list ----------------------------------------------

  trait_files <- list.files(trait_dir, pattern = ".rds", full.names = TRUE)
  trait_trees <- list.files(trait_tree_dir, pattern = ".tre", full.names = TRUE)
  time_trees  <- readRDS(time_trees)

  if(!is.null(n_reps)){
    trait_files <- trait_files[order(readr::parse_number(basename(trait_files)))]
    trait_files <- utils::head(trait_files, n_reps)
  }

  # --- cbs is replicate-invariant: build once from the first tree's tips ----

  tip_ref <- read.tree(trait_trees[1])$tip.label
  cbs <- build_cbs(occurrence_folder, tree_tips = tip_ref, min_coverage = min_coverage)

  # map protected-area cell ids to positions in this cbs (dropping PA cells with no species)
  locked_cells <- if(!is.null(protected_cells)) locked_cells_from_pa(protected_cells, cbs) else NULL

  curve_dirs <- c("random_fd_area", "max_fd_area", "max_pd_time_area", "max_pd_trait_area")
  for(d in curve_dirs){
    if(!dir.exists(file.path(output_base_dir, d))){
      dir.create(file.path(output_base_dir, d), recursive = TRUE)
    }
  }

  cl <- makePSOCKcluster(ncores)
  registerDoParallel(cl)
  on.exit(try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)

  # --- per replicate: four orders -> four FD-vs-area curves -----------------

  `%dopar%` <- foreach::`%dopar%`

  foreach(f = seq_along(trait_files), .packages = c("ape","arrow","Matrix","geometry")) %dopar% {

    source("R/build_cbs.R"); source("R/greedy_area_pd.R"); source("R/greedy_area_fd.R")
    source("R/area_fd_curve.R"); source("R/reduce_traits_pca.R"); source("R/robust_convhulln.R")

    i <- readr::parse_number(basename(trait_files[f]))

    done <- file.exists(file.path(output_base_dir, curve_dirs,
                                  paste0(curve_dirs, i, ".gz.parquet")))
    if(all(done) && !overwrite) return(invisible(NULL))

    traits_i <- readRDS(trait_files[f])
    if(!is.null(pca_variance)){
      traits_i <- reduce_traits_pca(traits_i, variance_retained = pca_variance)
    }

    time_phy_i  <- time_trees[[i]]
    trait_phy_i <- read.tree(
      paste(unlist(strsplit(trait_trees[f], split = "[0-9]+")), collapse = as.character(i)))

    # cell orders (all start from locked_cells)
    rand_order  <- c(as.integer(locked_cells),
                     sample(setdiff(seq_len(cbs$n_cells), locked_cells)))
    rand_order  <- rand_order[seq_len(min(length(rand_order),
                                          floor(max_area_frac * cbs$n_cells)))]

    fd_order    <- greedy_area_fd(traits_i, cbs, locked_cells = locked_cells,
                                  max_area_frac = max_area_frac)$order
    pdt_order   <- greedy_area_pd(time_phy_i, cbs, locked_cells = locked_cells,
                                  max_area_frac = max_area_frac)$order
    pdtr_order  <- greedy_area_pd(trait_phy_i, cbs, locked_cells = locked_cells,
                                  max_area_frac = max_area_frac)$order

    # FD-vs-area for each order at common breakpoints (same response for all four)
    area_fd_curve(rand_order, cbs, traits_i, pct_iter_area,
                  output_dir = file.path(output_base_dir, "random_fd_area"),
                  base_file_name = paste0("random_fd_area", i))
    area_fd_curve(fd_order, cbs, traits_i, pct_iter_area,
                  output_dir = file.path(output_base_dir, "max_fd_area"),
                  base_file_name = paste0("max_fd_area", i))
    area_fd_curve(pdt_order, cbs, traits_i, pct_iter_area,
                  output_dir = file.path(output_base_dir, "max_pd_time_area"),
                  base_file_name = paste0("max_pd_time_area", i))
    area_fd_curve(pdtr_order, cbs, traits_i, pct_iter_area,
                  output_dir = file.path(output_base_dir, "max_pd_trait_area"),
                  base_file_name = paste0("max_pd_trait_area", i))

    return(invisible(NULL))
  }

  # --- AUCs + surrogacy (same machinery as the species-level pipeline) ------

  auc_of <- function(sub){
    get_aucs(list.files(file.path(output_base_dir, sub), pattern = sub, full.names = TRUE))
  }
  random_aucs   <- auc_of("random_fd_area")
  max_fd_aucs   <- auc_of("max_fd_area")
  max_pdt_aucs  <- auc_of("max_pd_time_area")
  max_pdtr_aucs <- auc_of("max_pd_trait_area")

  all_aucs <-
    random_aucs   |> dplyr::select(iteration, random_fd_AUC    = AUC) |>
    dplyr::left_join(max_fd_aucs   |> dplyr::select(iteration, max_fd_AUC       = AUC), by = "iteration") |>
    dplyr::left_join(max_pdt_aucs  |> dplyr::select(iteration, max_pd_time_AUC  = AUC), by = "iteration") |>
    dplyr::left_join(max_pdtr_aucs |> dplyr::select(iteration, max_pd_trait_AUC = AUC), by = "iteration")

  surrogacy_scores <-
    all_aucs |>
    dplyr::mutate(
      surrogacy_time_for_fd  = (max_pd_time_AUC  - random_fd_AUC) / (max_fd_AUC - random_fd_AUC),
      surrogacy_trait_for_fd = (max_pd_trait_AUC - random_fd_AUC) / (max_fd_AUC - random_fd_AUC)
    )

  st <- surrogacy_scores$surrogacy_time_for_fd
  sr <- surrogacy_scores$surrogacy_trait_for_fd
  surrogacy_summary <-
    data.frame(
      n_replicates           = nrow(surrogacy_scores),
      mean_surrogacy_time    = mean(st, na.rm = TRUE),
      mean_surrogacy_trait   = mean(sr, na.rm = TRUE),
      median_surrogacy_time  = median(st, na.rm = TRUE),
      median_surrogacy_trait = median(sr, na.rm = TRUE),
      max_surrogacy_time     = max(st, na.rm = TRUE),
      max_surrogacy_trait    = max(sr, na.rm = TRUE),
      pct_trait_better_than_time = mean(sr > st, na.rm = TRUE) * 100,
      pct_trait_over_maxfd   = mean(sr > 1, na.rm = TRUE) * 100,
      pct_time_over_maxfd    = mean(st > 1, na.rm = TRUE) * 100
    )

  list(aucs             = all_aucs,
       surrogacy_scores = surrogacy_scores,
       summary          = surrogacy_summary)
}

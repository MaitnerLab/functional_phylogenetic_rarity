# Helpers for choosing n_penalty (the number of penalty pairs in the maximum-FD envelope).
#
# GreedyFD is a penalized heuristic, so the maximum-FD curve is only an approximation of
# the true FD ceiling; more penalty pairs give a tighter (higher) ceiling but cost linearly
# more time. Because the ceiling converges, there is a point beyond which extra pairs barely
# change the answer. tune_n_penalty() sweeps a range of n_penalty values and records the
# resulting FD ceiling and surrogacy; select_n_penalty() reads that output and returns the
# smallest n_penalty at which the ceiling has effectively plateaued.
#
# Intended to be run on a cheap (low-dimensional) case such as the shared-trait mammal set;
# the chosen n_penalty is then reused for the more expensive runs.

source("R/calc_species_level_surrogacy.R")


#' Sweep n_penalty and record the FD ceiling / surrogacy at each value.
#'
#' @param n_penalty_vector Values of n_penalty to try (ascending).
#' @param trait_dir,time_trees,trait_tree_dir As in calc_species_level_surrogacy().
#' @param tuning_base_dir Directory under which each n_penalty's curves are written
#'   (one sub-folder per value, e.g. <tuning_base_dir>/np50/). Kept separate from the
#'   real run output so it can be inspected or deleted freely.
#' @param output_file Path (.rds) to save the tuning table; a matching .csv is written too.
#'   Saved incrementally after each n_penalty so a long sweep is not lost.
#' @param pct_iter,ncores,n_reps As in calc_species_level_surrogacy(). Use a small n_reps
#'   (a handful) here - it is enough to locate the plateau.
#' @param plateau_tol If not NULL, stop the sweep early once the FD ceiling (mean_max_fd_AUC)
#'   changes by less than this relative amount between consecutive n_penalty values. The
#'   ceiling is monotone in n_penalty (nested draws), so once the increment is small it stays
#'   small - this avoids computing needlessly large (expensive) n_penalty values. Set NULL to
#'   always run the full n_penalty_vector.
#' @return A data frame: one row per n_penalty with the FD ceiling (mean_max_fd_AUC) and the
#'   surrogacy summary columns.
tune_n_penalty <- function(n_penalty_vector = c(10, 25, 50, 100, 200),
                           trait_dir,
                           time_trees,
                           trait_tree_dir,
                           tuning_base_dir,
                           output_file,
                           pct_iter = c(10,20,30,40,50,60,70,80,90,100),
                           ncores = 2,
                           n_reps = 5,
                           pca_variance = NULL,
                           plateau_tol = NULL){

  if(!dir.exists(dirname(output_file))){
    dir.create(dirname(output_file), recursive = TRUE)
  }

  # Resume support: if an output file already exists, keep its rows and skip any n_penalty
  # values already computed. This lets a crashed/partial sweep be finished without redoing
  # completed values, and prevents a partial file from being mistaken for a finished sweep.
  # (To force a fresh sweep, delete output_file first.)
  results <- NULL
  done <- numeric(0)
  if(file.exists(output_file)){
    results <- readRDS(output_file)
    done <- results$n_penalty
    message("Resuming tuning: ", length(done), " n_penalty value(s) already done (",
            paste(sort(done), collapse = ", "), ")")
  }

  for(np in sort(n_penalty_vector)){

    if(np %in% done){
      message("=== n_penalty = ", np, " already done, skipping ===")
      next
    }

    # resume: a saved sweep that had already reached its plateau is not extended (without this
    # check every re-run of a finished sweep computed one more, larger n_penalty value)
    if(!is.null(plateau_tol) && !is.null(results) && nrow(results) >= 2 && np > max(results$n_penalty)){
      y <- results$mean_max_fd_AUC # results is kept sorted by n_penalty
      rel <- abs(y[length(y)] - y[length(y) - 1]) / max(abs(y[length(y) - 1]), .Machine$double.eps)
      if(rel < plateau_tol){
        message("=== saved sweep already plateaued at n_penalty = ", max(results$n_penalty),
                "; not extending it ===")
        break
      }
    }

    message("=== tuning n_penalty = ", np, " ===")

    out <- calc_species_level_surrogacy(trait_dir       = trait_dir,
                                        time_trees      = time_trees,
                                        trait_tree_dir  = trait_tree_dir,
                                        output_base_dir = file.path(tuning_base_dir, paste0("np", np)),
                                        pct_iter        = pct_iter,
                                        ncores          = ncores,
                                        n_penalty       = np,
                                        n_reps          = n_reps,
                                        pca_variance    = pca_variance,
                                        overwrite       = TRUE) # must regenerate max_fd for each n_penalty

    # mean_max_fd_AUC is the FD ceiling; it depends only on n_penalty (not on the random
    # random_fd / max_pd draws), so it is the clean signal for locating the plateau.
    row <- cbind(n_penalty       = np,
                 mean_max_fd_AUC = mean(out$aucs$max_fd_AUC, na.rm = TRUE),
                 out$summary)

    results <- rbind(results, row)
    results <- results[order(results$n_penalty), , drop = FALSE]

    # save incrementally (rds + csv)
    saveRDS(results, output_file)
    utils::write.csv(results, sub("\\.rds$", ".csv", output_file), row.names = FALSE)

    message("   mean_max_fd_AUC = ", signif(row$mean_max_fd_AUC, 5),
            " | mean_surrogacy_trait = ", round(row$mean_surrogacy_trait, 4),
            " | pct_trait_over_maxfd = ", round(row$pct_trait_over_maxfd, 1))

    # early stop: if the FD ceiling has stopped rising meaningfully, no need to compute
    # larger (more expensive) n_penalty values
    if(!is.null(plateau_tol) && nrow(results) >= 2){
      y <- results$mean_max_fd_AUC # results is kept sorted by n_penalty
      rel <- abs(y[length(y)] - y[length(y) - 1]) / max(abs(y[length(y) - 1]), .Machine$double.eps)
      if(rel < plateau_tol){
        message("   FD ceiling plateaued (relative change ", signif(rel, 3),
                " < plateau_tol ", plateau_tol, "); stopping sweep at n_penalty = ", np)
        break
      }
    }
  }

  return(results)
}


#' Pick the smallest n_penalty at which the FD ceiling has plateaued.
#'
#' @param tuning Either the path to a tune_n_penalty() .rds output, or the data frame itself.
#' @param tol Relative-change tolerance. The plateau is the smallest n_penalty from which
#'   every further step changes `metric` by less than tol (default 1%).
#' @param metric Column to judge convergence on. Default "mean_max_fd_AUC" (the FD ceiling),
#'   which isolates the n_penalty effect; "mean_surrogacy_trait" also works.
#' @return A single n_penalty value (integer). Warns and returns the largest tested value if
#'   the metric has not converged within the tested range.
select_n_penalty <- function(tuning, tol = 0.01, metric = "mean_max_fd_AUC"){

  if(is.character(tuning)){
    if(!file.exists(tuning)){
      stop("Tuning file not found: ", tuning,
           ". Run tune_n_penalty() first.")
    }
    tuning <- readRDS(tuning)
  }

  tuning <- tuning[order(tuning$n_penalty), , drop = FALSE]
  x <- tuning$n_penalty
  y <- tuning[[metric]]

  if(length(x) == 1){ return(x[1]) }

  # relative change from each value to the next
  rel_change <- abs(diff(y)) / pmax(abs(y[-length(y)]), .Machine$double.eps)

  # smallest index i such that every step at or after i is below tol
  converged_from <- length(x) # default to the largest tested value
  for(i in seq_along(rel_change)){
    if(all(rel_change[i:length(rel_change)] < tol)){ converged_from <- i; break }
  }

  if(rel_change[length(rel_change)] >= tol){
    warning("n_penalty has not converged within the tested range (last relative change = ",
            signif(rel_change[length(rel_change)], 3), " >= tol = ", tol,
            "). Using the largest tested value (", max(x),
            "); consider extending n_penalty_vector.")
    return(max(x))
  }

  chosen <- x[converged_from]
  message("select_n_penalty: chose n_penalty = ", chosen,
          " (", metric, " within ", tol * 100, "% of its plateau)")
  return(chosen)
}


#' Plot the n_penalty tuning sweep, with the chosen value marked.
#'
#' @param tuning Either the path to a tune_n_penalty() .rds output, or the data frame itself.
#' @param chosen The chosen n_penalty (drawn as a dashed vertical line). If NULL it is
#'   computed with select_n_penalty(tol, metrics[1]).
#' @param metrics Columns to plot, one facet each. Default shows the FD ceiling (used for
#'   selection) and the mean trait-scaled surrogacy.
#' @param tol Passed to select_n_penalty() when chosen is NULL.
#' @return A ggplot object.
plot_n_penalty_tuning <- function(tuning,
                                  chosen = NULL,
                                  metrics = c("mean_max_fd_AUC", "mean_surrogacy_trait"),
                                  tol = 0.01){

  if(is.character(tuning)){ tuning <- readRDS(tuning) }
  tuning <- tuning[order(tuning$n_penalty), , drop = FALSE]

  if(is.null(chosen)){ chosen <- select_n_penalty(tuning, tol = tol, metric = metrics[1]) }

  # long format (base R, to avoid a tidyr dependency)
  long <- do.call(rbind, lapply(metrics, function(m){
    data.frame(n_penalty = tuning$n_penalty, metric = m, value = tuning[[m]])
  }))

  pretty_labs <- c(mean_max_fd_AUC      = "Maximum-FD ceiling (mean AUC)",
                   mean_surrogacy_trait = "Mean trait-scaled surrogacy",
                   mean_surrogacy_time  = "Mean time-scaled surrogacy")
  facet_labels <- ifelse(metrics %in% names(pretty_labs), pretty_labs[metrics], metrics)
  long$metric  <- factor(long$metric, levels = metrics, labels = facet_labels)

  ggplot2::ggplot(long, ggplot2::aes(x = n_penalty, y = value)) +
    ggplot2::geom_vline(xintercept = chosen, linetype = "dashed", color = "firebrick") +
    ggplot2::annotate("text", x = chosen, y = Inf,
                      label = paste0("  chosen n_penalty = ", chosen),
                      hjust = 0, vjust = 1.5, color = "firebrick", size = 3.2) +
    ggplot2::geom_line(color = "grey40") +
    ggplot2::geom_point(size = 2) +
    ggplot2::facet_wrap(~ metric, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = "n_penalty (penalty pairs in the maximum-FD envelope)",
                  y = NULL,
                  title = "n_penalty tuning sweep") +
    ggplot2::theme_bw()
}

# Design-free estimates of "how often is each tool preferred", for the Figure 2 sweeps.
#
# The raw per-point win share is NOT a usable statistic: the sweeps deliberately sample the
# (rate heterogeneity x trait coverage) plane unevenly (18c draws sigma log-uniformly, which piles
# points at low rate CV, and 18d refines boundaries), so an unconditional share measures the design.
# Two estimators that do not depend on sampling density are computed here.
#
#  (1) POST-STRATIFIED win share. Bin the plane, compute each tool's win fraction WITHIN each bin,
#      then average bins with equal weight. This is the win share you would observe under uniform
#      sampling of the plane, estimated from the existing runs; no new simulation needed.
#  (2) PLANE-AREA share. Fit the same GAM surfaces the figure uses, take the argmax on a regular
#      grid, and report the fraction of the mapped plane each tool wins. This is what the reader
#      sees in the figure.
#
# Both depend on the stated domain of the plane, so the domain is printed with the estimates.
# Usage: Rscript R/estimate_phase_shares.R [tag] [xmax]
#   tag "logn" (three tools, the Figure 2 source) or "sqrt" (four tools, adds square-root time)

suppressMessages({ library(dplyr); library(mgcv) })

args <- commandArgs(trailingOnly = TRUE)
tag  <- if (length(args) >= 1) args[1] else "sqrt"
xmax <- if (length(args) >= 2) as.numeric(args[2]) else 5.5
kval <- 7L
n_cv_bins <- 11L; n_cov_bins <- 10L; min_per_bin <- 3L

d <- read.csv(sprintf("tables/sim_three_way_random_%s.csv", tag))
tools <- c(time = "auc_time", trait = "auc_trait", fd = "auc_fd")
if ("auc_time_sqrt" %in% names(d)) tools <- c(tools, time_sqrt = "auc_time_sqrt")

d$denom <- d$auc_ceil - d$auc_random
d <- d[is.finite(d$denom) & d$denom > 0, ]
for (nm in names(tools)) d[[paste0("surr_", nm)]] <- pmin(pmax((d[[tools[[nm]]]] - d$auc_random) / d$denom, -1), 2)
scols <- paste0("surr_", names(tools))
d <- d[stats::complete.cases(d[, scols]), ]
d <- d[d$rate_cv <= xmax, ]
d$winner <- names(tools)[max.col(as.matrix(d[, scols]), ties.method = "first")]

metrics <- unique(d$metric)
out <- do.call(rbind, lapply(metrics, function(mt) {
  dm <- d[d$metric == mt, ]

  # (1) post-stratified: equal weight per occupied bin
  dm$cv_bin  <- cut(dm$rate_cv, breaks = seq(0, xmax, length.out = n_cv_bins + 1), include.lowest = TRUE)
  dm$cov_bin <- cut(dm$frac_measured, breaks = seq(0, 1, length.out = n_cov_bins + 1), include.lowest = TRUE)
  per_bin <- dm %>% group_by(cv_bin, cov_bin) %>%
    filter(n() >= min_per_bin) %>%
    summarise(across(everything(), ~NULL), .groups = "drop_last") %>% ungroup()
  bins <- dm %>% group_by(cv_bin, cov_bin) %>% filter(n() >= min_per_bin) %>%
    summarise(n = n(),
              !!!setNames(lapply(names(tools), function(w) rlang::quo(mean(winner == !!w))), names(tools)),
              .groups = "drop")
  ps <- vapply(names(tools), function(w) mean(bins[[w]]), numeric(1))

  # (2) plane area from the GAM surfaces used by the figure
  grid <- expand.grid(rate_cv = seq(0, xmax, length.out = 200),
                      frac_measured = seq(min(dm$frac_measured), 1, length.out = 200))
  P <- vapply(scols, function(cc) {
    f <- mgcv::gam(stats::reformulate(sprintf("te(rate_cv, frac_measured, k = %d)", kval), cc), data = dm)
    as.numeric(predict(f, grid))
  }, numeric(nrow(grid)))
  wi <- names(tools)[max.col(P, ties.method = "first")]
  area <- vapply(names(tools), function(w) mean(wi == w), numeric(1))

  data.frame(metric = mt, tool = names(tools),
             raw_share = as.numeric(vapply(names(tools), function(w) mean(dm$winner == w), numeric(1))),
             poststrat_share = as.numeric(ps),
             plane_area_share = as.numeric(area),
             n_points = nrow(dm), n_bins = nrow(bins), row.names = NULL)
}))

cat(sprintf("\ntag = %s | domain: rate CV 0 to %.1f, coverage %.2f to 1 | bins %dx%d, min %d points per bin\n",
            tag, xmax, min(d$frac_measured), n_cv_bins, n_cov_bins, min_per_bin))
cat("raw_share is reported ONLY to show how far it drifts from the design-free estimates.\n\n")
print(out %>% mutate(across(ends_with("share"), ~round(., 3))) %>% as.data.frame(), row.names = FALSE)

cat("\naveraged over the three metrics:\n")
print(out %>% group_by(tool) %>%
        summarise(raw = round(mean(raw_share), 3),
                  poststratified = round(mean(poststrat_share), 3),
                  plane_area = round(mean(plane_area_share), 3), .groups = "drop") %>%
        as.data.frame(), row.names = FALSE)

write.csv(out, sprintf("tables/phase_share_estimates_%s.csv", tag), row.names = FALSE)
cat(sprintf("\nwrote tables/phase_share_estimates_%s.csv\n", tag))

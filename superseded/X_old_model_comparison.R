# Alternative-evolutionary-model simulations (Supplementary Table S9 / Fig. 2b). Rebuilt producer
# for tables/model_comparison_summary.csv: for each model x rate-parameter, simulate traits, compute
# functional distinctiveness/uniqueness and phylogenetic distinctiveness (ED/MPD/NND) on the time-
# and trait-scaled trees, and correlate. Uses the committed engine R/simulate_correlations_model.R.
# (The original driver was never committed; this reproduces the CSV from the same model/param grid.)

library(phytools); library(dplyr); library(tidyr); library(tibble)
library(funrar); library(traittree); library(ape); library(mvMORPH); library(caper); library(phangorn)
source("superseded/simulate_correlations_model.R")

n_trees <- 10; n_tips <- 100; n_years <- 1000; seed <- 2005
grid <- list(
  BMvar     = c(0, 0.001, 0.005, 0.01, 0.1, 1),
  lognormal = c(0, 0.25, 0.5, 1, 2),
  OU        = c(0, 7e-04, 0.0035, 0.007, 0.035),
  EB        = c(0, -7e-04, -0.0023, -0.0046),
  Brownie   = c(1, 2, 10, 50))

targets  <- c("fd_all", "fu_all")
predvars <- c("ed_time","ed_trait","mpd_time","mpd_trait","nnd_time","nnd_trait")

out <- NULL
for(model in names(grid)) for(param in grid[[model]]){
  res <- simulate_correlations_model(model = model, param = param, max_measured = 10,
                                     n_trees = n_trees, n_tips = n_tips, n_years = n_years, seed = seed)
  cc <- res$correlations %>%
    filter(var1 %in% targets, var2 %in% predvars) %>%
    group_by(model, param, n_traits_measured, target = var1, var2) %>%
    summarise(cor = mean(value, na.rm = TRUE), .groups = "drop") %>%
    mutate(scale  = ifelse(grepl("_time$", var2), "time-scaled", "trait-scaled"),
           metric = toupper(sub("_.*", "", var2)))
  out <- bind_rows(out, cc)
}

out <- out[, c("model","param","n_traits_measured","target","var2","cor","scale","metric")]
write.csv(out, "tables/model_comparison_summary.csv", row.names = FALSE)
cat("wrote tables/model_comparison_summary.csv:", nrow(out), "rows\n")

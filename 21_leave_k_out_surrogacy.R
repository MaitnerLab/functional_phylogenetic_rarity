#' @note
#' Leave-k-out trait-coverage experiment on REAL data: the empirical counterpart of the coverage
#' axis of Figure 2.
#'
#' For every non-empty subset S of a taxon's measured traits, we ask which of three tools best
#' recovers a species' TRUE functional distinctiveness, defined as functional uniqueness over the
#' FULL trait set:
#'   traits : uniqueness computed from the visible traits S only
#'   time   : evolutionary distinctiveness on the time-scaled tree
#'   trait  : evolutionary distinctiveness on a tree rescaled using ONLY the visible traits S
#' Sweeping k = |S| from 1 to p turns the simulation claim ("with partial coverage the rescaled tree
#' beats the traits it was built from") into an empirical, testable statement, and locates the
#' coverage at which measured traits overtake the tree.
#'
#' Restricted to species with COMPLETE trait data so that no imputation, which would use the tree,
#' can leak into the target. Birds are complete as supplied (11,009 species); mammals reduce to
#' 1,042 species on the tree. See R/leave_k_out_surrogacy.R for the two design choices and for why
#' one reconstruction per tree suffices for all 2^p - 1 subsets.
#'
#' Resumable: one cached RDS per replicate tree in surrogacy_leave_k_out/. Re-running with a larger
#' n_trees only computes the new trees.

suppressMessages({library(dplyr); library(readr)})
source("R/leave_k_out_surrogacy.R")

n_trees_mammals <- 10   # 1,042 tips, cheap
n_trees_birds   <- 3    # 11,017 tips, roughly 12 minutes of reconstruction each

cache_dir <- "surrogacy_leave_k_out"

raw <- bind_rows(
  run_leave_k_out("mammals",
                  tree_file  = "phylogenies/mammal_trees.rds",
                  trait_file = "trait_data/unique_traits/mammals.rds",
                  cache_dir  = cache_dir, n_trees = n_trees_mammals),
  run_leave_k_out("birds",
                  tree_file  = "phylogenies/bird_trees.rds",
                  trait_file = "trait_data/unique_traits/birds.rds",
                  cache_dir  = cache_dir, n_trees = n_trees_birds))

write_csv(raw, "tables/leave_k_out_surrogacy_raw.csv")

# Per coverage level: how well each tool tracks total functional distinctiveness, and how often the
# rescaled tree beats the traits it was built from.
# NOTE: summarise() evaluates sequentially and a new column shadows the input column of the same
# name, so the means are given distinct names. Naming them r_trait_ed etc. would silently make the
# sd and pct columns functions of the group means rather than of the per-subset values.
summary_k <- raw %>%
  group_by(taxon, n_traits_total, k) %>%
  summarise(n_subsets      = n_distinct(traits),
            n_rows         = n(),
            rate_cv        = mean(rate_cv),
            mean_trait_ed  = mean(r_trait_ed),
            mean_traits    = mean(r_traits),
            mean_time_ed   = mean(r_time_ed),
            mean_time_sqrt = mean(r_time_sqrt_ed),
            mean_trait_var = mean(r_trait_var_ed),
            pct_trait_over_time_sqrt = mean(r_trait_ed > r_time_sqrt_ed),
            sd_trait_ed    = sd(r_trait_ed),
            sd_traits      = sd(r_traits),
            pct_trait_over_traits = mean(r_trait_ed > r_traits),
            pct_trait_over_time   = mean(r_trait_ed > r_time_ed),
            pct_traits_over_time  = mean(r_traits   > r_time_ed),
            .groups = "drop") %>%
  arrange(taxon, k)

write_csv(summary_k, "tables/leave_k_out_surrogacy_summary.csv")

# Held-out target: the same three tools scored against uniqueness on the traits NOT used to rescale
# the tree (undefined at full coverage). Answers whether the rescaled tree predicts independent trait
# dimensions or only recovers its inputs (C. Violle, Nov 2026).
summary_heldout <- raw %>%
  filter(!is.na(r_trait_ed_heldout)) %>%
  group_by(taxon, n_traits_total, k) %>%
  summarise(n_subsets = n_distinct(traits), n_rows = n(),
            mean_trait_ed_heldout = mean(r_trait_ed_heldout),
            mean_traits_heldout   = mean(r_traits_heldout),
            mean_time_ed_heldout  = mean(r_time_ed_heldout),
            mean_time_sqrt_heldout = mean(r_time_sqrt_ed_heldout),
            rho_trait_ed_heldout  = mean(rho_trait_ed_heldout),
            rho_traits_heldout    = mean(rho_traits_heldout),
            rho_time_ed_heldout   = mean(rho_time_ed_heldout),
            pct_trait_over_traits_heldout = mean(r_trait_ed_heldout > r_traits_heldout),
            pct_trait_over_time_heldout   = mean(r_trait_ed_heldout > r_time_ed_heldout),
            pct_trait_over_time_sqrt_heldout = mean(r_trait_ed_heldout > r_time_sqrt_ed_heldout),
            .groups = "drop") %>%
  arrange(taxon, k)
write_csv(summary_heldout, "tables/leave_k_out_heldout_summary.csv")
# Supplementary Table S17: the same summary formatted for the SI (rounded, reader-facing column names).
table_s17 <- summary_heldout %>%
  transmute(Class = tools::toTitleCase(taxon),
            `Traits measured (k)` = k,
            `Traits held out` = n_traits_total - k,
            Subsets = n_subsets,
            `Trait-scaled tree` = sprintf("%.2f", mean_trait_ed_heldout),
            `Measured traits` = sprintf("%.2f", mean_traits_heldout),
            `Time-scaled tree` = sprintf("%.2f", mean_time_ed_heldout),
            `Square-root time-scaled tree` = sprintf("%.2f", mean_time_sqrt_heldout),
            `Trait-scaled beats measured traits (%)` = round(100 * pct_trait_over_traits_heldout),
            `Trait-scaled beats time-scaled (%)` = round(100 * pct_trait_over_time_heldout))
write_csv(table_s17, "tables/TableS17_heldout_leave_k_out.csv")
cat("\n== mean correlation with uniqueness on the HELD-OUT traits only, by coverage ==\n")
print(as.data.frame(summary_heldout %>% select(taxon, k, n_subsets, mean_trait_ed_heldout, mean_traits_heldout, mean_time_ed_heldout, pct_trait_over_traits_heldout, pct_trait_over_time_heldout) %>%
  mutate(across(where(is.numeric) & !c(k, n_subsets), ~round(.x, 3)))))

cat("\n== mean correlation with TRUE (full-trait) functional uniqueness, by coverage ==\n")
print(as.data.frame(summary_k %>%
  select(taxon, k, n_subsets, rate_cv, mean_trait_ed, mean_traits, mean_time_ed,
         mean_time_sqrt, mean_trait_var,
         pct_trait_over_traits, pct_trait_over_time, pct_trait_over_time_sqrt)),
  row.names = FALSE, digits = 3)

cat("\n== crossover: smallest k at which measured traits overtake the rescaled tree ==\n")
print(as.data.frame(summary_k %>% group_by(taxon) %>%
  summarise(crossover_k = { i <- which(mean_traits > mean_trait_ed)
                            if (length(i)) min(k[i]) else NA_integer_ },
            p = first(n_traits_total), .groups = "drop")), row.names = FALSE)

cat("\nwrote tables/leave_k_out_surrogacy_raw.csv and tables/leave_k_out_surrogacy_summary.csv\n")
cat("DONE 21_leave_k_out_surrogacy\n")

# Remove the mammal rows from the two per-replicate gradient caches so that script 15 and
# R/compute_baseline_gradient_byrep.R recompute them: the mammal rows dated from 2026-08-14, before
# the longevity correction and the rebuild of the mammal unique-trait trees (2026-09-30). The
# pre-rebuild copies of both files are already in archive_unstandardized/tables/before_bird_rerun_*.
dir.create("archive_unstandardized/tables", recursive = TRUE, showWarnings = FALSE)
for(f in c("tables/single_trait_gradient_byrep.csv", "tables/baseline_gradient_byrep.csv")){
  if(!file.exists(f)) next
  b <- file.path("archive_unstandardized/tables", paste0("before_mammal_rerun_", basename(f))); if(!file.exists(b)) file.copy(f, b)
  d <- read.csv(f, stringsAsFactors = FALSE); n <- nrow(d); d <- d[d$taxon != "mammals", ]
  write.csv(d, f, row.names = FALSE); cat(f, ":", n, "->", nrow(d), "rows\n")
}

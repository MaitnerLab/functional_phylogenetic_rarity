# Remove the bird rows from the two per-replicate gradient caches so that scripts 15 and
# R/compute_baseline_gradient_byrep.R recompute them (mammal rows are kept). Originals are copied first.
dir.create("archive_unstandardized/tables", recursive = TRUE, showWarnings = FALSE)
for(f in c("tables/single_trait_gradient_byrep.csv", "tables/baseline_gradient_byrep.csv")){
  if(!file.exists(f)) next
  b <- file.path("archive_unstandardized/tables", paste0("before_bird_rerun_", basename(f))); if(!file.exists(b)) file.copy(f, b)
  d <- read.csv(f, stringsAsFactors = FALSE); n <- nrow(d); d <- d[d$taxon != "birds", ]
  write.csv(d, f, row.names = FALSE); cat(f, ":", n, "->", nrow(d), "rows\n")
}

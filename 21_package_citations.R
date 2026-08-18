# 21_package_citations.R
# Reproducibility bookkeeping for the manuscript. Two jobs:
#   1) record the exact version of every R package used in this workflow (renv -> renv.lock), and
#   2) enumerate every package the code loads and fetch its citation (citeR), written as BibTeX for
#      the reference manager and as a table, so the Supplementary "R packages" paragraph can be built.
#
# Outputs:
#   renv.lock                        exact package versions (renv snapshot)
#   tables/r_packages_used.csv       package -> which script(s) use it, with installed version
#   tables/r_packages.bib            BibTeX for every package, for the reference manager
#   tables/r_package_citations.rds   full citeR citation object
#
# citeR: remotes::install_github("MaitnerLab/citeR")

## 1) Enumerate the packages used across every R script, with installed versions -----------------
if(!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
if(!requireNamespace("citeR",   quietly = TRUE)) remotes::install_github("MaitnerLab/citeR", upgrade = "never")

used <- citeR::get_packages_used(".", "R", version_installed = TRUE)
dir.create("tables", showWarnings = FALSE)
write.csv(used, "tables/r_packages_used.csv", row.names = FALSE)
pcol <- intersect(c("package", "Package", "packages"), names(used))[1]
pkgs <- sort(unique(used[[pcol]]))
cat(length(pkgs), "packages used across the workflow\n")

## 2) Record exact versions with renv ------------------------------------------------------------
# renv::snapshot() writes renv.lock, pinning the version of every package the code loads. The first
# time renv is used in this project, run renv::init() once beforehand (it activates renv for the
# project; renv::deactivate() reverts it). On later runs, snapshot() alone keeps renv.lock current.
if(!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
try(renv::snapshot(prompt = FALSE))

## 3) Citations for every package (CRAN + GitHub) ------------------------------------------------
cites <- citeR::get_package_citations(used)
saveRDS(cites, "tables/r_package_citations.rds")
if(requireNamespace("knitr", quietly = TRUE))
  suppressWarnings(knitr::write_bib(intersect(pkgs, rownames(installed.packages())),
                                    file = "tables/r_packages.bib"))
cat("done: renv.lock, tables/r_packages_used.csv, tables/r_packages.bib, tables/r_package_citations.rds\n")

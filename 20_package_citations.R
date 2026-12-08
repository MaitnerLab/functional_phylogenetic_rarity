# 20_package_citations.R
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

# Scan only this project's own R source (root drivers + R/ helpers + superseded/), given as an
# explicit file list. A recursive scan from "." would readLines() every .rds/.RData in the (large,
# git-ignored) data folders, because the default pattern matches ".r" case-insensitively -- so we
# enumerate the .R files ourselves instead.
r_files <- unlist(lapply(c(".", "R", "superseded"),
                         function(d) list.files(d, pattern = "\\.[Rr]$", full.names = TRUE)))
used <- citeR::get_packages_used(r_files, version_installed = TRUE)
used <- used[, c("file", "package")]

# citeR captures library()/require() calls only; several packages are used exclusively as
# `pkg::fun` (e.g. fundiversity, future, wdpar), so also scan for namespace-qualified calls and
# union them in, otherwise the citation .bib would silently drop them.
ns_hits <- do.call(rbind, lapply(r_files, function(f) {
  txt <- readLines(f, warn = FALSE)
  # Drop full-line comments first: a package named only in a comment (e.g. a TODO suggesting
  # `dbscan::frNN`) is not a package the code uses and must not be cited.
  txt <- txt[!grepl("^\\s*#", txt)]
  p <- unlist(regmatches(txt, gregexpr("([A-Za-z][A-Za-z0-9.]+)(?=:::?)", txt, perl = TRUE)))
  p <- setdiff(unique(p),
               c("base", "utils", "stats", "methods", "graphics", "grDevices", "datasets", "tools"))
  if (length(p)) data.frame(file = f, package = p) else NULL
}))
used <- unique(rbind(used, ns_hits))
used <- used[!is.na(used$package) & used$package %in% rownames(installed.packages()), ]
used$version <- vapply(used$package,
                       function(x) as.character(packageVersion(x)), character(1))
used <- used[order(used$package, used$file), ]

dir.create("tables", showWarnings = FALSE)
write.csv(used, "tables/r_packages_used.csv", row.names = FALSE)
pkgs <- sort(unique(used$package))
cat(length(pkgs), "packages used across the workflow\n")

## 2) Record exact versions with renv ------------------------------------------------------------
# renv::snapshot() writes renv.lock, pinning the version of every package the code loads. The first
# time renv is used in this project, run renv::init() once beforehand (it activates renv for the
# project; renv::deactivate() reverts it). On later runs, snapshot() alone keeps renv.lock current.
if(!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
try(renv::snapshot(prompt = FALSE))

## 3) Citations for every package (CRAN + GitHub) ------------------------------------------------
# Some packages ship a CITATION that knitr/bibentry rejects (a missing field aborts the whole
# call), so build the .bib one package at a time and record which, if any, were skipped. The
# citeR citation object is a convenience export; keep it non-fatal too.
cites <- try(citeR::get_package_citations(used), silent = TRUE)
if (!inherits(cites, "try-error")) saveRDS(cites, "tables/r_package_citations.rds")

if (requireNamespace("knitr", quietly = TRUE)) {
  bib_pkgs <- intersect(pkgs, rownames(installed.packages()))
  ok <- character(0); bad <- character(0); lines <- character(0)
  for (p in bib_pkgs) {
    b <- tryCatch(utils::capture.output(suppressWarnings(knitr::write_bib(p, file = ""))),
                  error = function(e) NULL)
    if (is.null(b) || !length(b)) { bad <- c(bad, p); next }
    ok <- c(ok, p); lines <- c(lines, b, "")
  }
  writeLines(lines, "tables/r_packages.bib")
  cat("wrote tables/r_packages.bib for", length(ok), "packages",
      if (length(bad)) paste0(" (skipped: ", paste(bad, collapse = ", "), ")") else "", "\n")
}
cat("done: renv.lock, tables/r_packages_used.csv, tables/r_packages.bib, tables/r_package_citations.rds\n")

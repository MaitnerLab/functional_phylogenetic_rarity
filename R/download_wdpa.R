# One-time download of the global WDPA protected-area data from Protected Planet
# (https://www.protectedplanet.net/en/thematic-areas/wdpa) for the area-based surrogacy
# analysis (script 11).
#
# Output (git-ignored - large): spatial_data/protected_areas/
#   - WDPA_<Mon><Year>_Public.zip      : the raw monthly global release, and
#   - WDPA_<Mon><Year>_Public.gdb/     : the unzipped file geodatabase, and
#   - wdpa_IUCN_I_II.gpkg              : the IUCN category I-II subset that script 11 reads.
#
# APPROACH. We download the current global release directly from Protected Planet's CloudFront
# host, unzip the file geodatabase, and read ONLY the IUCN I-II polygons via a source-side SQL
# filter. This streams the ~1.7 GB zip to disk (memory-light) and never loads the whole 307k-
# polygon global layer into RAM - only the ~4k I-II polygons we keep. This is the path that was
# actually used to build the repo's wdpa_IUCN_I_II.gpkg (2026 release).
#
# (The `wdpar` package can also resolve + fetch the release automatically; it is kept as an
# alternative at the bottom. It was unreliable/segfaulting in the dev environment, so the direct
# download is the primary, documented path.)

suppressMessages({ library(sf) })

dest_dir <- "spatial_data/protected_areas"
dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)

# --- 1. resolve the current global release URL ----------------------------
# Protected Planet publishes the current global download at a stable CloudFront path:
#   https://d1gam3xoknrgr2.cloudfront.net/current/WDPA_<Mon><Year>_Public.zip
# where <Mon><Year> is the release month, e.g. "Aug2026". Releases land mid-month; if the
# current month 404s, fall back to the previous month.
release <- format(Sys.Date(), "%b%Y")               # e.g. "Aug2026"
base    <- "https://d1gam3xoknrgr2.cloudfront.net/current"
url     <- sprintf("%s/WDPA_%s_Public.zip", base, release)

zip_path <- file.path(dest_dir, basename(url))

# --- 2. download (streams to disk; ~1.7 GB) -------------------------------
if(!file.exists(zip_path)){
  options(timeout = 60 * 60)                          # allow a slow multi-GB download
  utils::download.file(url, zip_path, mode = "wb")
}

# --- 3. unzip the file geodatabase ----------------------------------------
utils::unzip(zip_path, exdir = dest_dir)
gdb <- list.files(dest_dir, pattern = "\\.gdb$", full.names = TRUE, include.dirs = TRUE)[1]

# the global geodatabase holds three layers; we want the polygons: WDPA_poly_<Mon><Year>
poly_layer <- grep("poly", sf::st_layers(gdb)$name, ignore.case = TRUE, value = TRUE)[1]

# --- 4. read only IUCN category I-II polygons, filtered at the source ------
# Keep IUCN management categories I-II (Zupan et al. 2014). Filtering in the SQL WHERE clause
# means only the matching polygons are ever read into memory.
q <- sprintf("SELECT * FROM \"%s\" WHERE IUCN_CAT IN ('Ia','Ib','II')", poly_layer)
wdpa_I_II <- sf::st_read(gdb, query = q, quiet = TRUE)

# --- 5. save the small subset that script 11 reads ------------------------
# protected_area_cells() reads this .gpkg directly (its default categories already match, so
# the filter there is a harmless no-op).
sf::st_write(wdpa_I_II, file.path(dest_dir, "wdpa_IUCN_I_II.gpkg"), delete_dsn = TRUE, quiet = TRUE)

message("Saved ", nrow(wdpa_I_II), " IUCN I-II protected areas to ",
        file.path(dest_dir, "wdpa_IUCN_I_II.gpkg"))

# In 11_area_level_surrogacy.R set:
#   wdpa_path <- "spatial_data/protected_areas/wdpa_IUCN_I_II.gpkg"


# --- alternative: let `wdpar` resolve + fetch the release -----------------
# If you prefer the package to find the current release for you (and it works in your
# environment), this is equivalent to steps 1-3 above:
#
# if(!requireNamespace("wdpar", quietly = TRUE)) install.packages("wdpar")
# url      <- wdpar::wdpa_url("global", wait = TRUE)
# zip_path <- file.path(dest_dir, basename(url))
# utils::download.file(url, zip_path, mode = "wb")
# utils::unzip(zip_path, exdir = dest_dir)
# ... then continue from step 3 (unzip) / step 4 (SQL filter) above.

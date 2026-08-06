# One-time download of the global WDPA protected-area data from Protected Planet
# (https://www.protectedplanet.net/en/thematic-areas/wdpa) for the area-based surrogacy
# analysis (script 12). Uses the `wdpar` package, which resolves the current monthly release
# and downloads it directly - no manual download and no headless browser needed for the
# GLOBAL dataset (country-level downloads would need phantomjs; global does not).
#
# Output (git-ignored - large): spatial_data/protected_areas/
#   - the raw monthly release (kept by wdpa_fetch in download_dir), and
#   - wdpa_IUCN_I_II.gpkg : the IUCN category I-II subset that script 12 reads.
#
# NOTE: the global release is large (~a few GB) and importing it is memory-heavy. If
# wdpa_fetch() runs out of memory, use the memory-light alternative at the bottom, which
# downloads the raw file and reads only the I-II polygons via a source-side SQL filter.

if(!requireNamespace("wdpar", quietly = TRUE)) install.packages("wdpar")
library(wdpar)
library(sf)

dest_dir <- "spatial_data/protected_areas"
dir.create(dest_dir, recursive = TRUE, showWarnings = FALSE)

# --- primary path: fetch the current global WDPA release ------------------

# Downloads to dest_dir and returns it as an sf (raw file is retained in dest_dir).
wdpa <- wdpar::wdpa_fetch("global",
                          download_dir  = dest_dir,
                          wait          = TRUE,
                          force_download = FALSE)

# Keep only IUCN category I-II (manuscript / Zupan et al. 2014) and save a small subset for
# script 12. protected_area_cells() can read this .gpkg directly (its default categories
# already match, so the filter there is a harmless no-op).
wdpa_I_II <- wdpa[wdpa$IUCN_CAT %in% c("Ia", "Ib", "II"), ]
sf::st_write(wdpa_I_II,
             file.path(dest_dir, "wdpa_IUCN_I_II.gpkg"),
             delete_dsn = TRUE)

message("Saved ", nrow(wdpa_I_II), " IUCN I-II protected areas to ",
        file.path(dest_dir, "wdpa_IUCN_I_II.gpkg"))

# In 12_area_level_surrogacy.R set:
#   wdpa_path <- "spatial_data/protected_areas/wdpa_IUCN_I_II.gpkg"


# --- memory-light alternative (download only, filter at the source) --------
# Use this instead of wdpa_fetch() if importing the whole global layer runs out of memory.
#
# url <- wdpar::wdpa_url("global", wait = TRUE)
# zip_path <- file.path(dest_dir, basename(url))
# utils::download.file(url, zip_path, mode = "wb")
# utils::unzip(zip_path, exdir = dest_dir)
# gdb <- list.files(dest_dir, pattern = "\\.gdb$", full.names = TRUE, include.dirs = TRUE)[1]
# poly_layer <- grep("poly", sf::st_layers(gdb)$name, ignore.case = TRUE, value = TRUE)[1]
# wdpa_I_II <- sf::st_read(gdb, query = sprintf(
#   "SELECT * FROM \"%s\" WHERE IUCN_CAT IN ('Ia','Ib','II')", poly_layer))
# sf::st_write(wdpa_I_II, file.path(dest_dir, "wdpa_IUCN_I_II.gpkg"), delete_dsn = TRUE)

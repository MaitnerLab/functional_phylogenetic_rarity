# Fetch openly licensed photographs for a set of species (Wikipedia page image via the Wikipedia REST
# summary API, licence and author from Wikimedia Commons extmetadata). Keeps only CC0, public-domain
# and CC BY files (no share-alike); saves a 300 px thumbnail per species in figures/candidates/photos/ and writes
# the attribution needed for a credit line to tables/species_photo_credits.csv.
# Usage: Rscript R/fetch_species_photos.R [species list file; default tables/species_shift_labelled.csv]
#        Rscript R/fetch_species_photos.R <species list file> append
#   "append" keeps the rows already in tables/species_photo_credits.csv (photographs that were checked by eye and
#   hand-picked replacements) and fetches only species that have no row there yet.
suppressMessages({ library(jsonlite); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
lab <- read.csv(if(length(args)) args[1] else "tables/species_shift_labelled.csv", stringsAsFactors = FALSE)
dir.create("figures/candidates/photos", showWarnings = FALSE, recursive = TRUE)
ua <- "functional-phylogenetic-rarity figure script"
get_json <- function(url){ tryCatch(fromJSON(url, simplifyVector = TRUE), error = function(e) NULL) }
options(HTTPUserAgent = ua)
# share-alike (SA) licences are rejected along with NC and ND: the figure is published in a CC BY article
ok_licence <- function(x) !is.na(x) && grepl("^(CC0|Public domain|CC BY( |-)|CC-BY|CC BY 2|CC BY 3|CC BY 4)", x, ignore.case = TRUE) && !grepl("NC|ND|SA", x)
is_photo_title <- function(t) !grepl("\\.(png|svg|gif)$", t, ignore.case = TRUE) && !grepl("map|range|distribution|locator|diagram|skull|skeleton|specimen|museum|stamp|drawing|illustration", t, ignore.case = TRUE)
# licence and author of a Commons file; NULL when the file has no reusable licence
commons_info <- function(file_title){
  m <- get_json(sprintf("https://commons.wikimedia.org/w/api.php?action=query&titles=%s&prop=imageinfo&iiprop=extmetadata|url&iiurlwidth=400&format=json",
                        utils::URLencode(file_title, reserved = TRUE)))
  pg <- if(!is.null(m)) m$query$pages[[1]] else NULL
  ii <- if(!is.null(pg) && !is.null(pg$imageinfo)) pg$imageinfo[1, ] else NULL
  if(is.null(ii)) return(NULL)
  em <- ii$extmetadata
  lic <- if(!is.null(em$LicenseShortName)) em$LicenseShortName$value else NA
  art <- if(!is.null(em$Artist)) gsub("<[^>]+>", "", em$Artist$value) else NA
  if(!ok_licence(lic)) return(NULL)
  list(lic = lic, art = art, thumb = if(!is.null(ii$thumburl)) ii$thumburl else NA) }
# candidate files: the Wikipedia page image first, then the first few Commons search hits for the binomial
candidate_files <- function(sp){
  out <- character(0)
  s <- get_json(sprintf("https://en.wikipedia.org/api/rest_v1/page/summary/%s", utils::URLencode(sp)))
  if(!is.null(s) && !is.null(s$originalimage)) out <- paste0("File:", utils::URLdecode(sub("\\?.*$", "", basename(s$originalimage$source))))
  q <- get_json(sprintf("https://commons.wikimedia.org/w/api.php?action=query&list=search&srsearch=%s&srnamespace=6&srlimit=8&format=json",
                        utils::URLencode(sprintf("\"%s\" filetype:bitmap", gsub("_", " ", sp)), reserved = TRUE)))
  hits <- if(!is.null(q)) q$query$search else NULL
  if(is.data.frame(hits) && nrow(hits) > 0) out <- c(out, hits$title)
  unique(out[vapply(out, is_photo_title, logical(1))]) }
append <- length(args) >= 2 && args[2] == "append" && file.exists("tables/species_photo_credits.csv")
rows <- if(append) read.csv("tables/species_photo_credits.csv", stringsAsFactors = FALSE) else NULL
if(append) lab <- lab[!lab$species %in% rows$species, , drop = FALSE]
for(i in seq_len(nrow(lab))){
  sp <- lab$species[i]; got <- FALSE
  for(ft in candidate_files(sp)){
    ci <- commons_info(ft); if(is.null(ci) || is.na(ci$thumb)) next
    dest <- sprintf("figures/candidates/photos/%s.jpg", sp)
    r <- tryCatch({ utils::download.file(ci$thumb, dest, mode = "wb", quiet = TRUE, headers = c("User-Agent" = ua)); TRUE }, error = function(e) FALSE)
    if(!r) next
    rows <- bind_rows(rows, data.frame(species = sp, status = "ok", file = dest, licence = ci$lic, author = ci$art, commons_file = ft,
                                       page = paste0("https://commons.wikimedia.org/wiki/", utils::URLencode(ft, reserved = TRUE)), source = "Wikimedia Commons"))
    cat(sprintf("%-32s ok | %s | %s | %s\n", sp, ci$lic, substr(ci$art, 1, 30), ft)); flush.console(); got <- TRUE; break
  }
  if(!got){ rows <- bind_rows(rows, data.frame(species = sp, status = "no reusable photograph found")); cat(sprintf("%-32s none\n", sp)) }
}
write.csv(rows, "tables/species_photo_credits.csv", row.names = FALSE)
cat("photos saved:", sum(rows$status == "ok"), "of", nrow(rows), "; credits in tables/species_photo_credits.csv\n")

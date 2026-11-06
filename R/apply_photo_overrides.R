# Replace or drop individual species photographs after R/fetch_species_photos.R, so that every photograph in
# Figure 6 is CC BY, CC0 or public domain (no share-alike), which is what a CC BY journal article needs.
# Hand-picked replacements live in tables/species_photo_overrides.csv:
#   action  "replace" downloads `url` over figures/candidates/photos/<species>.jpg and rewrites that species'
#           row of tables/species_photo_credits.csv; "drop" marks the species as having no usable photograph
#           (it then keeps a text label in the figure).
#   crop    optional "cx,cy,frac": centre of the square crop as fractions of width and height, and its side as a
#           fraction of the shorter image side (default "0.5,0.5,1", the centred square). Used by
#           R/build_fig_species_shift.R.
# The photograph being replaced is kept in figures/candidates/photos/replaced/.
# Usage: Rscript R/apply_photo_overrides.R      (then: Rscript R/build_fig_species_shift.R composite)
ov <- read.csv("tables/species_photo_overrides.csv", stringsAsFactors = FALSE, na.strings = "")
cr <- read.csv("tables/species_photo_credits.csv", stringsAsFactors = FALSE)
if(!"source" %in% names(cr)) cr$source <- ifelse(cr$status == "ok", "Wikimedia Commons", NA)
if(!"crop" %in% names(cr)) cr$crop <- NA_character_
ua <- "functional-phylogenetic-rarity figure script"
dir.create("figures/candidates/photos/replaced", showWarnings = FALSE, recursive = TRUE)
for(i in seq_len(nrow(ov))){
  sp <- ov$species[i]; k <- match(sp, cr$species); if(is.na(k)) stop("not in credits table: ", sp)
  dest <- sprintf("figures/candidates/photos/%s.jpg", sp)
  keep <- sprintf("figures/candidates/photos/replaced/%s.jpg", sp)
  if(file.exists(dest) && !file.exists(keep)) file.copy(dest, keep)
  if(ov$action[i] == "drop"){
    cr[k, c("status", "file", "licence", "author", "commons_file", "page", "source", "crop")] <- list("no photograph without a share-alike licence", NA, NA, NA, NA, NA, NA, NA)
    if(file.exists(dest)) file.remove(dest)
    cat(sprintf("%-28s dropped\n", sp)); next }
  ok <- tryCatch({ utils::download.file(ov$url[i], dest, mode = "wb", quiet = TRUE, headers = c("User-Agent" = ua)); TRUE }, error = function(e) FALSE)
  if(!ok) stop("download failed: ", sp)
  cr[k, c("status", "file", "licence", "author", "commons_file", "page", "source", "crop")] <-
    list("ok", dest, ov$licence[i], ov$author[i], NA, ov$page[i], ov$source[i], ov$crop[i])
  cat(sprintf("%-28s replaced | %s | %s | %s\n", sp, ov$licence[i], ov$author[i], ov$source[i]))
}
write.csv(cr, "tables/species_photo_credits.csv", row.names = FALSE)
cat("licences now in use:\n"); print(table(cr$licence[cr$status == "ok"]))

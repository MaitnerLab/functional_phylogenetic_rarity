# Figure: how species-level priorities change between the dated and the trait-scaled tree
# (P. Roehrdanz, Oct 2026). Input: tables/species_shift.csv (R/build_species_shift_data.R).
#
#   named    figures/candidates/species_shift_named.png
#            log10 ED on the dated tree against log10 ED on the trait-scaled tree, one hexagon-density panel per
#            class (shared density scale), example species as ringed points with binomial and common name.
#            The dashed curve is the line of EQUAL RANK: for each dated-tree value, the trait-scaled value with the
#            same percentile (a quantile-quantile curve). Species on it keep their standing; species above it are
#            more distinct after rescaling, species below it less. A 1:1 line would be meaningless because the two
#            axes have different units (million years against standardized trait distance).
#   photos   figures/candidates/species_shift_photos.png
#            the same panels with openly licensed photographs of the labelled species around the border: species
#            that rank higher after rescaling (above the curve) along the top, species that rank lower along the
#            bottom, and species in the top 100 on BOTH trees down the right side; leader lines join photo to point.
#            Photos and credits: R/fetch_species_photos.R, tables/species_photo_credits.csv.
#   composite        figures/Fig_species_places.png = main-text Figure 6 (maps a, b + PHOTO panels c, d)
#   composite_named  figures/candidates/Fig_species_places_named.png (earlier text-label version of c, d)
#
# Colours are deliberately neutral (grey density, black rings): teal and pink are reserved throughout the paper
# for the dated and the trait-scaled tree, and this figure combines the two. Species with no trait record
# (terminal branch of zero on the trait-scaled tree) are excluded from the density and from the examples.
# Usage: Rscript R/build_fig_species_shift.R [which=all|named,photos,composite,composite_named]
suppressMessages({ library(dplyr); library(ggplot2); library(ggrepel); library(patchwork); library(scales); library(magick) })
args <- commandArgs(trailingOnly = TRUE); which <- if(length(args) >= 1) strsplit(args[1], ",")[[1]] else "all"
want <- function(x) "all" %in% which || x %in% which
dir.create("figures/candidates", showWarnings = FALSE)
d <- read.csv("tables/species_shift.csv", stringsAsFactors = FALSE) %>% filter(continent != "Antarctica")
d$taxon <- factor(d$taxon, levels = c("Mammals", "Birds"))
common_override <- c(Orycteropus_afer = "aardvark", Ornithorhynchus_anatinus = "platypus", Dromiciops_gliroides = "monito del monte",
  Tarsipes_rostratus = "honey possum", Talpa_altaica = "Siberian mole", Heterocephalus_glaber = "naked mole-rat", Struthio_camelus = "common ostrich",
  Struthio_molybdophanes = "Somali ostrich", Opisthocomus_hoazin = "hoatzin", Apteryx_owenii = "little spotted kiwi", Dromaius_novaehollandiae = "emu",
  Alticola_semicanus = "Mongolian mountain vole", Alticola_strelzowi = "Strelzov's mountain vole", Melomys_obiensis = "Obi mosaic-tailed rat",
  Atlantisia_rogersi = "Inaccessible Island rail", Gallirex_porphyreolophus = "purple-crested turaco", Caprimulgus_manillensis = "Philippine nightjar",
  Platyspiza_crassirostris = "vegetarian finch", Thaumastura_cora = "Peruvian sheartail")
d$cname <- ifelse(d$species %in% names(common_override), common_override[d$species], tolower(d$common_name))
# proper nouns back to upper case after the lower-casing of database names
for(pn in c("hispaniolan", "ungava", "siberian", "mongolian", "strelzov", "obi ", "inaccessible island", "somali", "philippine", "atlantic", "congo", "african", "asian", "indian", "american", "australian", "madagascar", "chinese", "japanese", "european", "north ", "south ", "east ", "west "))
  d$cname <- gsub(paste0("\\b", pn), paste0(toupper(substr(pn, 1, 1)), substr(pn, 2, nchar(pn))), d$cname)
d$label <- ifelse(is.na(d$cname), gsub("_", " ", d$species), paste0(gsub("_", " ", d$species), "\n(", d$cname, ")"))
dm <- d %>% filter(!no_trait_record)

# example species: top 3 on each tree, and the 3 largest shifts each way among species in the top 10 percent on
# at least one tree. Examples must be WELL MEASURED (at least three quarters of the class's traits recorded):
# with one or two recorded traits a species sits where imputation put it, and the first automatic picks were
# exactly such species (Trinomys albispinus, Congosorex polli, Oryzorictes hova: one or two traits each).
# Species whose outlier status rests on an implausible database value are excluded by name, with the reason.
implausible <- c(Alticola_semicanus = "Amniote records 10 litters per year (z = 6.3); the other Alticola have 2")
# At most ONE SPECIES PER GENUS is shown (B. Maitner, Dec 2026): each of the four lists (top on the trait-scaled
# tree, top on the dated tree, largest gains, largest losses) is walked in order, a species already chosen from an
# earlier list counts towards the list, and a species whose genus is already shown is skipped, so sister species
# with near-identical values (the two ostriches, three Horornis bush warblers) do not fill several slots.
genus_of <- function(s) sub("_.*$", "", s)
annot_set <- function(dd, k_top = 3, k_shift = 3){
  dd <- dd %>% filter(n_traits_recorded >= 0.75 * n_traits_total, !species %in% names(implausible))
  cand <- dd %>% filter(pct_time >= 90 | pct_trait >= 90)
  lists <- list(dd %>% arrange(rank_trait), dd %>% arrange(rank_time), cand %>% arrange(desc(log_ratio)), cand %>% arrange(log_ratio))
  k <- c(k_top, k_top, k_shift, k_shift); picked <- character(0)
  for(i in seq_along(lists)){ n <- 0
    for(sp in lists[[i]]$species){ if(n >= k[i]) break
      if(sp %in% picked){ n <- n + 1; next }
      if(genus_of(sp) %in% genus_of(picked)) next
      picked <- c(picked, sp); n <- n + 1 } }
  dd[match(picked, dd$species), ] }
ann <- dm %>% group_by(taxon) %>% group_modify(~ annot_set(.x)) %>% ungroup()
write.csv(ann %>% select(taxon, species, cname, order, continent, ed_time, ed_trait, rank_time, rank_trait, log_ratio, n_traits_recorded), "tables/species_shift_labelled.csv", row.names = FALSE)

# equal-rank (quantile-quantile) curve per class, on log10 axes
qq_curve <- function(dd, n = 200){ p <- seq(0.002, 0.998, length.out = n)
  data.frame(x = quantile(log10(dd$ed_time), p), y = quantile(log10(dd$ed_trait), p)) }
qq <- dm %>% group_by(taxon) %>% group_modify(~ qq_curve(.x)) %>% ungroup()
# where each example sits: top 100 on both trees, gained standing (better rank on the trait tree), or lost
ann$side <- ifelse(ann$rank_time <= 100 & ann$rank_trait <= 100, "both", ifelse(ann$rank_trait < ann$rank_time, "gained", "lost"))

theme_fig <- theme_bw(base_size = 10) + theme(panel.grid.minor = element_blank(), plot.tag = element_text(face = "bold"), legend.position = "right",
                                              legend.key.height = unit(0.9, "cm"), plot.title = element_text(size = 11, face = "bold"))
lab_x <- "log10 evolutionary distinctiveness, dated tree"; lab_y <- "log10 evolutionary distinctiveness, trait-scaled tree"
dens_fill <- function(lim = NULL) scale_fill_gradient(low = "grey92", high = "grey25", name = "Species per hexagon", trans = "sqrt", limits = lim)

base_panel <- function(tx, tag, labels = TRUE, lim = NULL){
  dd <- dm %>% filter(taxon == tx); aa <- ann %>% filter(taxon == tx); qc <- qq %>% filter(taxon == tx)
  p <- ggplot(dd, aes(log10(ed_time), log10(ed_trait))) + geom_hex(bins = 45, colour = NA) + dens_fill(lim) +
    geom_path(data = qc, aes(x, y), linetype = "dashed", colour = "black", linewidth = 0.5) +
    geom_point(data = aa, shape = 21, size = 2.6, fill = "white", colour = "black", stroke = 0.8) +
    labs(x = lab_x, y = lab_y, tag = tag, title = tx) + theme_fig
  if(labels) p <- p + geom_text_repel(data = aa, aes(label = label), size = 2.4, lineheight = 0.85, max.overlaps = Inf, min.segment.length = 0,
                                      segment.size = 0.25, segment.colour = "grey30", box.padding = 0.6, fontface = "italic")
  p }
# shared density scale: the larger of the two panels' maximum hexagon counts
hex_max <- max(sapply(c("Mammals", "Birds"), function(tx){ b <- ggplot_build(base_panel(tx, "", FALSE)); max(b$data[[1]]$count) }))
curve_note <- function(p, tx){ dd <- dm %>% filter(taxon == tx); xr <- range(log10(dd$ed_time)); yr <- range(log10(dd$ed_trait))
  p + annotate("text", x = xr[1], y = yr[2], label = "more distinct after rescaling", hjust = 0, vjust = 1, size = 2.6, colour = "grey30") +
      annotate("text", x = xr[2], y = yr[1], label = "less distinct after rescaling", hjust = 1, vjust = 0, size = 2.6, colour = "grey30") }

if(want("named")){
  fig <- (curve_note(base_panel("Mammals", "a", lim = c(1, hex_max)), "Mammals") | curve_note(base_panel("Birds", "b", lim = c(1, hex_max)), "Birds")) + plot_layout(guides = "collect")
  ggsave("figures/candidates/species_shift_named.png", fig, width = 13, height = 6.3, dpi = 200)
  ggsave("figures/candidates/species_shift_named.pdf", fig, width = 13, height = 6.3); cat("wrote named\n") }

# ---- photo border -------------------------------------------------------------------------------------------
# Photographs of the example species around the border of each panel: species ranking higher after rescaling
# along the top, species ranking lower along the bottom, species in the top 100 on BOTH trees down the right.
# Leader lines run from each ringed point to the nearest edge of its photograph. The panel has a fixed aspect
# ratio (PANEL_ASPECT), from which the photo height in data units is solved so photographs are square at any
# figure size. Species with no usable photograph keep a text label inside the panel.
have_photos <- file.exists("tables/species_photo_credits.csv")
PANEL_ASPECT <- 1.1
if(have_photos){
  cr <- read.csv("tables/species_photo_credits.csv", stringsAsFactors = FALSE) %>% filter(status == "ok")
  # files that are museum specimens rather than live animals (checked by eye); these species keep a text label instead
  cr <- cr %>% filter(!species %in% c("Alticola_semicanus", "Melomys_obiensis"))
  # images are cropped to a centred square; where that would cut the animal (a wide drawing on a white ground),
  # the whole image is kept and padded to a square with white instead
  pad_species <- c("Atlantisia_rogersi")
  # hand-set label positions for species shown without a photograph: offsets from the point in units of the
  # panel's x and y data ranges
  label_offsets <- list(Alticola_strelzowi = c(-0.005, 0.10), Melomys_obiensis = c(0.03, -0.10), Dicrostonyx_hudsonius = c(0.21, 0.055))
  # a credits row may carry its own crop box "cx,cy,frac" (centre as fractions of width and height, side as a
  # fraction of the shorter image side; see R/apply_photo_overrides.R); the default is the centred square
  if(!"crop" %in% names(cr)) cr$crop <- NA_character_
  square <- function(f, pad = FALSE, crop = NA){ im <- image_read(f); g <- image_info(im)
    if(pad){ s <- max(g$width, g$height); im <- image_extent(image_background(im, "white", flatten = TRUE), sprintf("%dx%d", s, s), gravity = "center", color = "white")
    } else { cc <- if(is.na(crop)) c(0.5, 0.5, 1) else as.numeric(strsplit(crop, ",")[[1]])
      s <- round(cc[3] * min(g$width, g$height))
      x0 <- min(max(round(cc[1] * g$width - s / 2), 0), g$width - s); y0 <- min(max(round(cc[2] * g$height - s / 2), 0), g$height - s)
      im <- image_crop(im, sprintf("%dx%d+%d+%d", s, s, x0, y0)) }
    as.raster(image_resize(im, "300x300")) }
  photo_panel <- function(tx, tag, cap_size = 2.2, note_size = 2.6){
    dd <- dm %>% filter(taxon == tx); aa <- ann %>% filter(taxon == tx) %>% mutate(img = cr$file[match(species, cr$species)]) %>% filter(!is.na(img))
    xr <- range(log10(dd$ed_time)); yr <- range(log10(dd$ed_trait)); dx <- diff(xr); dy <- diff(yr)
    top <- aa %>% filter(side == "gained") %>% arrange(log10(ed_time)); bot <- aa %>% filter(side == "lost") %>% arrange(log10(ed_time)); rgt <- aa %>% filter(side == "both") %>% arrange(desc(log10(ed_trait)))
    eT <- nrow(top) > 0; eB <- nrow(bot) > 0; eR <- nrow(rgt) > 0
    s <- 0.17 * dx                                   # photo width in x units
    corridor <- 0.12 * dx                            # space between the data area and the right-hand photographs
    capf <- 0.13; gapf <- 0.04                       # caption band and gap, as fractions of dy
    X <- dx + if(eR) corridor + s + 0.03 * dx else 0.02 * dx
    # y extent Y solves Y = dy + (rows with photos) * (photo height + caption + gap) with photo height = s * Y / (A * X)
    Y <- dy * (1 + (eT + eB) * (capf + gapf) + (2 - eT - eB) * 0.02) / (1 - (eT + eB) * s / (PANEL_ASPECT * X))
    sy <- s * Y / (PANEL_ASPECT * X)                 # photo height in y units (square on the page)
    place <- function(set, where){ n <- nrow(set); if(!n) return(NULL)
      if(where == "top")   { set$cx <- xr[1] + (seq_len(n) - 0.5) * dx / n; set$cy <- yr[2] + gapf * dy + sy / 2; set$ax <- set$cx; set$ay <- set$cy - sy / 2
                             set$tx <- set$cx; set$ty <- set$cy + sy / 2 + 0.012 * dy; set$tv <- 0 }
      if(where == "bottom"){ set$cx <- xr[1] + (seq_len(n) - 0.5) * dx / n; set$cy <- yr[1] - gapf * dy - sy / 2; set$ax <- set$cx; set$ay <- set$cy + sy / 2
                             set$tx <- set$cx; set$ty <- set$cy - sy / 2 - 0.012 * dy; set$tv <- 1 }
      if(where == "right") { slot <- dy / max(n, 3); set$cx <- xr[2] + corridor + s / 2; set$cy <- yr[2] - sy / 2 - (seq_len(n) - 1) * slot; set$ax <- set$cx - s / 2; set$ay <- set$cy
                             set$tx <- set$cx; set$ty <- set$cy - sy / 2 - 0.012 * dy; set$tv <- 1 }
      set }
    # a row of five or more photographs leaves little room between captions: long common names wrap onto a second
    # line and the caption is set slightly smaller
    wrap_common <- function(lbl) vapply(strsplit(lbl, "
", fixed = TRUE), function(z){ if(length(z) == 2 && nchar(z[2]) > 20) z[2] <- paste(strwrap(z[2], width = 16), collapse = "
")
      paste(z, collapse = "
") }, character(1))
    dense <- function(set){ if(is.null(set)) return(NULL); set$cap <- if(nrow(set) >= 5) wrap_common(set$label) else set$label; set$cs <- if(nrow(set) >= 5) 0.9 else 1; set }
    ph <- bind_rows(dense(place(top, "top")), dense(place(bot, "bottom")), dense(place(rgt, "right")))
    p <- base_panel(tx, tag, labels = FALSE, lim = c(1, hex_max))
    p$layers <- p$layers[1:2]                         # hexagons and equal-rank curve; ringed points are re-added on top of the leader lines
    p <- p + annotate("rect", xmin = xr[1], xmax = xr[2], ymin = yr[1], ymax = yr[2], fill = NA, colour = "grey30", linewidth = 0.4) +
      annotate("segment", x = log10(ph$ed_time), y = log10(ph$ed_trait), xend = ph$ax, yend = ph$ay, colour = "grey35", linewidth = 0.3) +
      geom_point(data = ann %>% filter(taxon == tx), shape = 21, size = 2.6, fill = "white", colour = "black", stroke = 0.8) +
      geom_text_repel(data = ann %>% filter(taxon == tx, !(species %in% ph$species), !(species %in% names(label_offsets))), aes(label = label), size = cap_size, lineheight = 0.85,
                      max.overlaps = Inf, min.segment.length = 0, segment.size = 0.25, box.padding = 0.9, fontface = "italic",
                      xlim = xr, ylim = yr, nudge_y = -0.11 * dy, direction = "both", force = 4, point.padding = 0.4, seed = 3)
    # species without a photograph whose label position is set by hand (three neighbouring points in mammals)
    fx <- ann %>% filter(taxon == tx, !(species %in% ph$species), species %in% names(label_offsets))
    if(nrow(fx)){ off <- do.call(rbind, label_offsets[fx$species]); fx$lx <- log10(fx$ed_time) + off[, 1] * dx; fx$ly <- log10(fx$ed_trait) + off[, 2] * dy
      p <- p + annotate("segment", x = log10(fx$ed_time), y = log10(fx$ed_trait), xend = fx$lx, yend = fx$ly - sign(off[, 2]) * 0.022 * dy, colour = "grey30", linewidth = 0.25) +
        annotate("text", x = fx$lx, y = fx$ly, label = fx$label, size = cap_size, fontface = "italic", lineheight = 0.85) +
        geom_point(data = fx, shape = 21, size = 2.6, fill = "white", colour = "black", stroke = 0.8) }
    for(i in seq_len(nrow(ph)))
      p <- p + annotation_raster(square(ph$img[i], pad = ph$species[i] %in% pad_species, crop = cr$crop[match(ph$species[i], cr$species)]), xmin = ph$cx[i] - s / 2, xmax = ph$cx[i] + s / 2, ymin = ph$cy[i] - sy / 2, ymax = ph$cy[i] + sy / 2) +
        annotate("rect", xmin = ph$cx[i] - s / 2, xmax = ph$cx[i] + s / 2, ymin = ph$cy[i] - sy / 2, ymax = ph$cy[i] + sy / 2, fill = NA, colour = "grey20", linewidth = 0.3) +
        annotate("text", x = ph$tx[i], y = ph$ty[i], label = ph$cap[i], size = cap_size * ph$cs[i], vjust = ph$tv[i], fontface = "italic", lineheight = 0.85)
    y_lo <- yr[1] - if(eB) (capf + gapf) * dy + sy else 0.02 * dy
    # corner notes sit on a white ground so the leader lines that cross the corners do not strike through them
    p + annotate("label", x = xr[1] + 0.01 * dx, y = yr[2] - 0.01 * dy, label = "more distinct after rescaling", hjust = 0, vjust = 1, size = note_size, colour = "grey30",
                 fill = "white", linewidth = 0, label.padding = unit(0.12, "lines")) +
      annotate("label", x = xr[2] - 0.01 * dx, y = yr[1] + 0.01 * dy, label = "less distinct after rescaling", hjust = 1, vjust = 0, size = note_size, colour = "grey30",
               fill = "white", linewidth = 0, label.padding = unit(0.12, "lines")) +
      (if(eR) annotate("text", x = xr[2] + corridor + s / 2, y = yr[2] + 0.012 * dy, label = "top 100 on\nboth trees", hjust = 0.5, vjust = 0, size = note_size, colour = "grey30", lineheight = 0.85)) +
      coord_cartesian(xlim = c(xr[1], xr[1] + X), ylim = c(y_lo, y_lo + Y), expand = FALSE, clip = "off") +
      scale_x_continuous(breaks = pretty(xr, 5)[pretty(xr, 5) >= xr[1] & pretty(xr, 5) <= xr[2]]) +
      scale_y_continuous(breaks = pretty(yr, 5)[pretty(yr, 5) >= yr[1] & pretty(yr, 5) <= yr[2]]) +
      theme(panel.border = element_blank(), panel.grid = element_blank(), aspect.ratio = PANEL_ASPECT) }
  # density legend below the panels, horizontal with the title on top, matching the map legend of panels a, b
  photo_fig <- function(tags) (photo_panel("Mammals", tags[1]) | photo_panel("Birds", tags[2])) + plot_layout(guides = "collect") &
    theme(legend.position = "bottom", legend.key.width = unit(1.6, "cm"), legend.key.height = unit(0.45, "cm"),
          legend.title = element_text(size = 8.5), legend.title.position = "top") }
if(want("photos") && have_photos){
  ggsave("figures/candidates/species_shift_photos.png", photo_fig(c("a", "b")), width = 12, height = 8.2, dpi = 200); cat("wrote photos\n") }

# ---- Figure 6: composite with the place maps (maps a, b from R/build_fig_edshare_maps.R; species c, d) ---------
# "composite" uses the photograph version of panels c, d (P. Roehrdanz, Nov 2026); "composite_named" rebuilds the
# earlier text-label version to figures/candidates/Fig_species_places_named.png.
stack_with_maps <- function(bottom_png, out_png){
  top <- image_read("figures/Fig_edshare_ratio.png")
  bot <- image_border(image_trim(image_read(bottom_png)), "white", "40x40")   # drop the margin left by the fixed panel aspect
  w <- min(image_info(top)$width, image_info(bot)$width)
  flat <- function(im) image_background(image_resize(im, paste0(w, "x")), "white", flatten = TRUE)
  image_write(image_append(c(flat(top), flat(bot)), stack = TRUE), out_png, format = "png"); cat("wrote", out_png, "\n") }
if(want("composite") && have_photos && file.exists("figures/Fig_edshare_ratio.png")){
  ggsave("figures/candidates/species_shift_photos_cd.png", photo_fig(c("c", "d")), width = 12, height = 8.2, dpi = 200)
  stack_with_maps("figures/candidates/species_shift_photos_cd.png", "figures/Fig_species_places.png")
  # credits for the photographs actually shown (Supplementary Table S18)
  shown <- ann %>% filter(species %in% cr$species) %>% arrange(taxon, desc(side == "gained"), desc(side == "both"), log10(ed_time))
  credits <- shown %>% transmute(Panel = ifelse(taxon == "Mammals", "c", "d"), Species = gsub("_", " ", species), `Common name` = cname,
      Position = c(gained = "top row", both = "right column", lost = "bottom row")[side],
      Author = sub("^No machine-readable author provided[.] (.*) assumed [(]based on copyright claims[)][.]$", "\\1 (assumed; no author recorded at source)", cr$author[match(species, cr$species)]), Licence = cr$licence[match(species, cr$species)], Source = cr$page[match(species, cr$species)])
  write.csv(credits, "tables/TableS18_figure6_photo_credits.csv", row.names = FALSE); cat("wrote tables/TableS18_figure6_photo_credits.csv
") }
if("composite_named" %in% which && file.exists("figures/Fig_edshare_ratio.png")){
  fig <- (curve_note(base_panel("Mammals", "c", lim = c(1, hex_max)), "Mammals") | curve_note(base_panel("Birds", "d", lim = c(1, hex_max)), "Birds")) + plot_layout(guides = "collect")
  ggsave("figures/candidates/species_shift_named_cd.png", fig, width = 12, height = 5.8, dpi = 200)
  stack_with_maps("figures/candidates/species_shift_named_cd.png", "figures/candidates/Fig_species_places_named.png") }
cat("DONE\n")

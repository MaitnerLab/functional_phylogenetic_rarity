# Shared colour palette for ALL manuscript figures. Single source of truth: change colours here and
# re-run the figure scripts (each figure sources this file). Palette: "Seacon deep" (neon/80s vibe,
# colourblind-checked). Add new named roles here as figures need them (keep them colourblind-distinct).
#
# Assignment (decided with the user):
#   time       teal   - time-scaled PD (recessive baseline / current standard)
#   trait      pink   - trait-scaled PD (the highlight / our method)
#   functional violet - direct functional diversity (FD)
#   richness   amber  - species richness (a 4th category in some figures; stays distinct under CB as yellow)
#   random     grey   - random / null baseline
PAL <- c(
  time       = "#006D77",
  time_sqrt  = "#6FC5CE",   # square-root-transformed dated tree: a lighter teal, so the two
                            # dated-tree arms read as a family and are told apart by lightness
  trait      = "#FF4FA3",
  blend      = "#4C6FD6",   # blended trait + phylogenetic distances: the OTHER route to combining,
                            # a blue that sits apart from both the teal (time) and pink (trait) families
  functional = "#9D4EDD",
  richness   = "#E6C400",
  random     = "#8A8F98"
)

# Diverging ramp for trait-minus-time difference maps: teal (time-favoured) -> white -> pink
# (trait-favoured). Use with scale_*_gradient2(low = PAL_DIV$low, mid = PAL_DIV$mid, high = PAL_DIV$high).
PAL_DIV <- list(low = unname(PAL[["time"]]), mid = "#FFFFFF", high = unname(PAL[["trait"]]))
# Note: signed VALUE maps that are not a time-vs-trait comparison (e.g. raw PDI in build_fig4_maps.R)
# use a canned colourblind-safe diverging (ColorBrewer RdBu) rather than a palette-tied ramp.

# Build a named colour vector for whatever label strings a given figure uses, e.g.
#   pal_named("Time-scaled PD", "Trait-scaled PD", "Direct FD (measured)")
# Pass NULL for a role to omit it. Order of returned vector follows the non-NULL arguments.
pal_named <- function(time_lab = "Time-scaled", trait_lab = "Trait-scaled", fd_lab = "Functional",
                      richness_lab = NULL, random_lab = NULL){
  labs <- c(time = time_lab, trait = trait_lab, functional = fd_lab,
            richness = richness_lab, random = random_lab)
  labs <- labs[!vapply(labs, is.null, logical(1))]
  setNames(unname(PAL[names(labs)]), unlist(labs))
}

# Build Fig 1 (concept), three-tool version: the same four species described by each of the three
# tools the paper compares, under clock-like (top) and non-clock (bottom) evolution.
#
#   column 1  measured traits      (violet)  - species in trait space; only the measured axis is seen
#   column 2  time-scaled tree     (teal)    - branch lengths in units of time
#   column 3  blended distances    (blue)    - trait and phylogenetic distances mixed, then UPGMA
#   column 4  trait-scaled tree    (pink)    - branch lengths in units of inferred phenotypic change
# Columns 3 and 4 are the two routes to COMBINING both sources. Drawing the blend as its UPGMA tree
# is what makes their difference visible: the blend invents a topology, so its tree need not match
# the phylogeny in columns 2 and 4, whereas rescaling changes only the units on the original one.
#
# Node and tip symbols are filled by trait value on a shared scale in every panel, so a large colour
# change along a branch becomes a long branch in column 3. Edge colour encodes the TOOL, matching
# the palette used by Figure 2, so the reader learns the three colours here and reads the phase
# diagram with them. Supersedes R/build_fig1_concept.R (two-tool version).
suppressMessages(library(ape))
source("R/palette.R")

topo <- "((A:2,B:2):2,(C:2,D:2):2);"                 # fixed ultrametric topology
tr   <- read.tree(text = topo)

# Trait values by node number (tips 1..4, then internal nodes). t1 is the MEASURED trait, t2 an
# unmeasured one; the trees are scaled by t1 alone, which is the practitioner's situation.
set_tv <- function(tr, A, B, C, D, root, ab, cd){
  tv <- numeric(Ntip(tr) + tr$Nnode)
  tv[match(c("A","B","C","D"), tr$tip.label)] <- c(A, B, C, D)
  tv[getMRCA(tr, tr$tip.label)] <- root
  tv[getMRCA(tr, c("A","B"))]   <- ab
  tv[getMRCA(tr, c("C","D"))]   <- cd
  tv
}
scen <- list(
  clock = list(
    t1 = set_tv(tr, A = 8,  B = 6,   C = 4, D = 6, root = 6, ab = 7,   cd = 5),
    t2 = c(A = 6.2, B = 7.4, C = 8.6, D = 4.8)),
  nonclock = list(
    t1 = set_tv(tr, A = 10, B = 5.5, C = 5, D = 7, root = 6, ab = 5.8, cd = 6.2),
    t2 = c(A = 5.4, B = 8.8, C = 4.6, D = 7.6)))

trait_tree <- function(tr, tv){ t2 <- tr; t2$edge.length <- abs(tv[tr$edge[,1]] - tv[tr$edge[,2]]); t2 }

# UPGMA on a mix of scaled phylogenetic and trait distances, the other route to combining. a is the
# weight on the phylogeny; 0.25 is the value used in the analyses.
blend_tree <- function(tr, tv, a = 0.25){
  nm <- function(m) m / max(m)
  tips <- tr$tip.label
  Dp <- nm(cophenetic.phylo(tr))[tips, tips]
  Dt <- nm(as.matrix(dist(tv[match(tips, tr$tip.label)])))
  dimnames(Dt) <- list(tips, tips)
  bt <- as.phylo(hclust(as.dist(a * Dp + (1 - a) * Dt), method = "average"))
  # Blended distances are scaled to unit maximum, so this tree is ~10x shallower than the others.
  # Depth is arbitrary for a dendrogram, and matching it keeps tip labels inside the panel and the
  # four columns visually comparable.
  bt$edge.length <- bt$edge.length *
    (max(node.depth.edgelength(tr)) / max(node.depth.edgelength(bt)))
  bt
}

lo <- 4; hi <- 10; ncl <- 256; pal_v <- hcl.colors(ncl, "viridis")
col_of <- function(v) pal_v[pmin(ncl, pmax(1, round(1 + (ncl - 1) * (v - lo) / (hi - lo))))]

png("figures/Fig1_three_tools.png", width = 3100, height = 1650, res = 210)
layout(matrix(c(1:4, 5:8, rep(9, 4)), nrow = 3, byrow = TRUE), heights = c(1, 1, 0.30))
par(mar = c(3.2, 3.4, 3.0, 1.2), oma = c(0, 3.6, 1.4, 0), xpd = NA)

# ---- column 1: what measured traits alone can see -----------------------------------------------
plot_traits <- function(sc, header){
  vio  <- unname(PAL[["functional"]])
  tips <- tr$tip.label
  x <- sc$t1[match(tips, tr$tip.label)]
  y <- sc$t2[tips]
  seg_y <- lo - 2.0
  plot(NA, xlim = c(lo - 0.9, hi + 0.9), ylim = c(seg_y - 1.3, hi + 1.0),
       xlab = "", ylab = "", axes = FALSE)
  # the trait space: one axis measured, one not. The greyed axis exists but was never recorded.
  rect(lo - 0.7, lo - 0.7, hi + 0.7, hi + 0.7, border = "grey80")
  axis(2, at = seq(lo, hi, 2), cex.axis = 0.8, col = "grey75", col.axis = "grey55", lwd = 1)
  mtext("Unmeasured trait", side = 2, line = 1.9, cex = 0.78, col = "grey55")
  text(hi + 0.55, hi + 0.45, "not recorded", cex = 0.7, col = "grey55", adj = 1)
  # drop each species onto the measured axis: this projection is all the practitioner has
  segments(x, y, x, seg_y, col = "grey82", lty = 3)
  segments(lo - 0.8, seg_y, hi + 0.8, seg_y, col = vio, lwd = 2.4)
  ticks <- seq(lo, hi, 2)
  segments(ticks, seg_y, ticks, seg_y - 0.22, col = vio)
  text(ticks, seg_y - 0.62, ticks, cex = 0.8, col = "grey25")
  text(mean(c(lo, hi)), seg_y - 1.15, "Measured trait", cex = 0.88)
  # uniqueness of the most extreme species = distance to its nearest neighbour on that axis
  foc <- which.max(x); nn <- order(abs(x - x[foc]))[2]
  arrows(x[foc], seg_y + 0.55, x[nn], seg_y + 0.55, code = 3, length = 0.045, col = vio, lwd = 1.8)
  text(mean(c(x[foc], x[nn])), seg_y + 1.05, sprintf("uniqueness of %s", tips[foc]),
       cex = 0.76, col = vio)
  points(x, y, pch = 21, bg = col_of(x), col = "grey20", cex = 2.3, lwd = 1.4)
  points(x, rep(seg_y, length(x)), pch = 21, bg = col_of(x), col = "grey20", cex = 1.9, lwd = 1.2)
  text(x, y + 0.66, tips, cex = 0.88)
  if (nzchar(header)) title(main = header, line = 0.8, cex.main = 1.25, col.main = vio)
}

# ---- columns 2 to 4: the trees -------------------------------------------------------------------
# tip_vals must be NAMED by species, because UPGMA reorders tips: indexing by position would paint
# each symbol with another species' trait value. node_vals is supplied only for trees whose internal
# nodes ARE reconstructed ancestors; a blend dendrogram's nodes are cluster joins, not ancestral
# states, so they are drawn hollow to say so.
plot_tree <- function(tree, tip_vals, header, edge_col, node_vals = NULL){
  plot.phylo(tree, edge.color = edge_col, edge.width = 3.4, cex = 1.05, label.offset = 0.22,
             x.lim = c(0, max(node.depth.edgelength(tree)) * 1.45))
  xy <- get("last_plot.phylo", envir = .PlotPhyloEnv); n <- Ntip(tree)
  points(xy$xx[1:n], xy$yy[1:n], pch = 21, bg = col_of(tip_vals[tree$tip.label]),
         col = "grey20", cex = 2.2, lwd = 1.4)
  ni <- (n + 1):(n + tree$Nnode)
  if (is.null(node_vals)) {
    points(xy$xx[ni], xy$yy[ni], pch = 23, bg = "white", col = "grey55", cex = 1.7, lwd = 1.2)
  } else {
    points(xy$xx[ni], xy$yy[ni], pch = 23, bg = col_of(node_vals[ni]), col = "grey20",
           cex = 2.0, lwd = 1.4)
  }
  if (nzchar(header)) title(main = header, line = 0.8, cex.main = 1.25, col.main = edge_col)
}

# trait values at the tips, addressed by species name
tip_of <- function(tv) stats::setNames(tv[seq_len(Ntip(tr))], tr$tip.label)

for (i in seq_along(scen)) {
  sc <- scen[[i]]; hdr <- if (i == 1) c("Measured traits", "Time-scaled tree",
                                        "Blended distances", "Trait-scaled tree") else rep("", 4)
  tv <- sc$t1; tips <- tip_of(tv)
  plot_traits(sc, hdr[1])
  plot_tree(tr,                    tips, hdr[2], unname(PAL[["time"]]),  node_vals = tv)
  plot_tree(blend_tree(tr, tv),    tips, hdr[3], unname(PAL[["blend"]]))          # hollow nodes
  plot_tree(trait_tree(tr, tv),    tips, hdr[4], unname(PAL[["trait"]]), node_vals = tv)
}

mtext("Clock-like evolution", side = 2, line = 1.6, outer = TRUE, at = 0.80, cex = 1.05, font = 2)
mtext("Non-clock evolution",  side = 2, line = 1.6, outer = TRUE, at = 0.42, cex = 1.05, font = 2)
mtext(paste("Both combining routes use the measured trait only. Rescaling keeps the original topology and",
            "its ancestral states (filled diamonds); blending builds its own tree, whose nodes are",
            "cluster joins rather than ancestors (hollow)."),
      side = 3, line = -0.2, outer = TRUE, cex = 0.72, col = "grey35")

# ---- shared colour bar ---------------------------------------------------------------------------
par(mar = c(3.6, 22, 0.6, 22))
image(x = seq(lo, hi, length = ncl), y = 1, z = matrix(seq(lo, hi, length = ncl), ncol = 1),
      col = pal_v, axes = FALSE, xlab = "", ylab = "")
axis(1, cex.axis = 0.9); box()
mtext("Trait value (observed at tips, reconstructed at nodes)", side = 1, line = 2.4, cex = 0.95)
dev.off()
cat("wrote figures/Fig1_three_tools.png\n")

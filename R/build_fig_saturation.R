# Figure S2: convex-hull FRic saturation schematic. Illustrates that protecting only the species at
# the vertices of trait space captures 100% of convex-hull functional richness (the hull is unchanged)
# yet leaves most interior species functionally unrepresented. Two panels over the same point cloud.

library(ggplot2); library(patchwork)
# Colourful schematic, but deliberately NOT the shared method palette: this illustrates hull vertices
# vs interior species (red = extremes, blue = hull), which are NOT the time/trait/functional methods.

set.seed(7)
n <- 230
pts <- data.frame(x = runif(n), y = runif(n))
v   <- chull(pts$x, pts$y)                 # convex-hull vertex indices
pts$vertex <- FALSE; pts$vertex[v] <- TRUE
hull <- pts[c(v, v[1]), ]                   # closed hull polygon

# functional "representation": interior species within eps of a protected (vertex) species
eps <- 0.045
vx <- pts[pts$vertex, c("x","y")]
nearest <- apply(pts[, c("x","y")], 1, function(p) min(sqrt((vx$x - p[1])^2 + (vx$y - p[2])^2)))
pts$represented <- nearest <= eps
pct_repr <- round(100 * mean(pts$represented))

# eps circles around protected vertices (drawn as polygons)
circ <- do.call(rbind, lapply(seq_len(nrow(vx)), function(i){
  th <- seq(0, 2*pi, length.out = 60)
  data.frame(id = i, x = vx$x[i] + eps*cos(th), y = vx$y[i] + eps*sin(th))
}))

base <- theme_void(base_size = 11) + theme(plot.title = element_text(size = 11, hjust = 0.5),
        plot.margin = margin(6,6,6,6), panel.border = element_rect(colour="grey70", fill=NA))

HULL_COL <- "#2166AC"; VERT_COL <- "#D7301F"   # blue hull, red extreme (vertex) species
pA <- ggplot() +
  geom_polygon(data = hull, aes(x, y), fill = HULL_COL, alpha = 0.12, colour = HULL_COL) +
  geom_point(data = subset(pts, !vertex), aes(x, y), colour = "grey60", size = 1.6) +
  geom_point(data = subset(pts,  vertex), aes(x, y), colour = VERT_COL, size = 3) +
  ggtitle("Protect the trait-space extremes\n(convex-hull FRic = 100%)") + base

pB <- ggplot() +
  geom_polygon(data = circ, aes(x, y, group = id), fill = VERT_COL, alpha = 0.08, colour = NA) +
  geom_point(data = subset(pts, !represented), aes(x, y), colour = "grey60", size = 1.6) +
  geom_point(data = subset(pts,  represented & !vertex), aes(x, y), colour = VERT_COL, size = 1.6) +
  geom_point(data = subset(pts,  vertex), aes(x, y), colour = VERT_COL, size = 3) +
  ggtitle(sprintf("...but only %d%% of species have a\nprotected functional counterpart", pct_repr)) + base

p <- pA + pB
ggsave("figures/FigS2_hull_saturation.png", p, width = 8.4, height = 4.3, dpi = 300)
ggsave("figures/FigS2_hull_saturation.pdf", p, width = 8.4, height = 4.3)
cat("wrote figures/FigS2_hull_saturation.png/.pdf  (represented =", pct_repr, "%)\n")

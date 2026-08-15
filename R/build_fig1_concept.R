# Build Fig 1 (concept): time-scaled vs trait-scaled phylogenies under clock-like vs non-clock
# evolution, with tips and internal nodes COLOR-CODED by their (reconstructed) trait value.
# Branch length in the trait-scaled tree = |trait difference| between the two nodes it connects,
# so a large colour change across a branch becomes a long branch on the right.
suppressMessages(library(ape))
source("R/palette.R")

topo <- "((A:2,B:2):2,(C:2,D:2):2);"                 # fixed ultrametric topology
tr   <- read.tree(text=topo)

# trait values by node number (tips 1..4, internal nodes) for each scenario
set_tv <- function(tr, A,B,C,D, root, ab, cd){
  tv <- numeric(Ntip(tr)+tr$Nnode)
  tv[match(c("A","B","C","D"), tr$tip.label)] <- c(A,B,C,D)
  tv[getMRCA(tr, tr$tip.label)] <- root
  tv[getMRCA(tr, c("A","B"))]   <- ab
  tv[getMRCA(tr, c("C","D"))]   <- cd
  tv
}
tv_clock  <- set_tv(tr, A=8,  B=6,   C=4, D=6, root=6, ab=7,   cd=5)   # equal steps -> proportional
tv_nonclk <- set_tv(tr, A=10, B=5.5, C=5, D=7, root=6, ab=5.8, cd=6.2) # A evolves fast

# trait-scaled trees: branch length = |trait difference| along the branch
trait_tree <- function(tr, tv){ t2 <- tr; t2$edge.length <- abs(tv[tr$edge[,1]]-tv[tr$edge[,2]]); t2 }
clock_trait  <- trait_tree(tr, tv_clock)
nonclk_trait <- trait_tree(tr, tv_nonclk)

# colour scale (shared across scenarios)
lo <- 4; hi <- 10; ncol <- 256; pal <- hcl.colors(ncol, "viridis")
col_of <- function(v) pal[pmin(ncol, pmax(1, round(1 + (ncol-1)*(v-lo)/(hi-lo))))]

png("figures/Fig1_concept.png", width=1800, height=1500, res=200)
layout(matrix(c(1,2, 3,4, 5,5), nrow=3, byrow=TRUE), heights=c(1,1,0.32))
par(mar=c(1.5,4,3,1.5), oma=c(0,3,0,0), xpd=NA)

plot_one <- function(tree, tv, main){
  plot.phylo(tree, edge.color="grey45", edge.width=3.2, cex=1.1, label.offset=0.18,
             x.lim=c(0, max(node.depth.edgelength(tree))*1.22))
  xy <- get("last_plot.phylo", envir=.PlotPhyloEnv); n <- Ntip(tree)
  points(xy$xx[1:n], xy$yy[1:n], pch=21, bg=col_of(tv[1:n]), col="grey20", cex=2.1, lwd=1.4)      # tips
  ni <- (n+1):(n+tree$Nnode)
  points(xy$xx[ni], xy$yy[ni], pch=23, bg=col_of(tv[ni]), col="grey20", cex=2.0, lwd=1.4)          # nodes
  if(nzchar(main)) title(main=main, line=0.6, cex.main=1.2)
}

plot_one(tr,           tv_clock,  "Time-scaled")
plot_one(clock_trait,  tv_clock,  "Trait-scaled")
plot_one(tr,           tv_nonclk, "")
plot_one(nonclk_trait, tv_nonclk, "")

mtext("Clock-like evolution", side=2, line=1.4, outer=TRUE, at=0.80, cex=1.05, font=2)
mtext("Non-clock evolution",  side=2, line=1.4, outer=TRUE, at=0.42, cex=1.05, font=2)

# colour bar
par(mar=c(3.4,10,0.5,10))
image(x=seq(lo,hi,length=ncol), y=1, z=matrix(seq(lo,hi,length=ncol),ncol=1),
      col=pal, axes=FALSE, xlab="", ylab="")
axis(1, cex.axis=0.9); box()
mtext("Reconstructed trait value", side=1, line=2.3, cex=1.0)
dev.off()
cat("wrote figures/Fig1_concept.png\n")

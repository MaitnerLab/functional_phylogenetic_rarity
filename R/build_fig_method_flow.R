# Method schematic (new main-text figure, placeholder "Fig. X"): how a trait-scaled phylogeny is
# built. A miniature of the real pipeline: a dated tree + trait table with gaps -> multivariate
# Brownian-motion fit (Rphylopars) -> reconstructed phenotype at every node and imputed tips ->
# each branch replaced by the phenotypic change inferred along it (topology unchanged).
# Traits are simulated with one fast-evolving lineage (C) so the rescaling is visible; the fit
# itself uses the dated tree, exactly as in the analyses.
suppressMessages({library(ape); library(Rphylopars)})
set.seed(3)
tr <- read.tree(text="(((A:1,B:1):1,C:2):1,(D:1.5,E:1.5):1.5);"); n <- Ntip(tr)
sim <- tr; fast <- which(tr$edge[,2] == which(tr$tip.label=="C")); sim$edge.length[fast] <- sim$edge.length[fast]*6
X <- rTraitCont(sim, model="BM", sigma=1); Y <- 0.8*X + rTraitCont(sim, sigma=0.6); Z <- -0.5*X + rTraitCont(sim, sigma=0.8)
obs <- data.frame(species=tr$tip.label, t1=X, t2=Y, t3=Z)
obs$t2[obs$species=="C"] <- NA; obs$t3[obs$species=="E"] <- NA          # missing records
fit <- phylopars(trait_data=obs, tree=tr); rec <- fit$anc_recon; rn <- rownames(rec)
val <- function(node){ i <- if(node<=n) match(tr$tip.label[node], rn) else { m <- match(as.character(node), rn); if(is.na(m)) node else m }; rec[i, ] }
ttr <- tr; ttr$edge.length <- apply(tr$edge, 1, function(e) sqrt(sum((val(e[1])-val(e[2]))^2)))
allv <- sapply(1:(n+tr$Nnode), function(i) val(i)[1]); pal <- hcl.colors(100, "viridis")
col_of <- function(v) pal[pmax(1, pmin(100, round(1+99*(v-min(allv))/(max(allv)-min(allv)))))]
imp <- c("C","E")
draw_tree <- function(phy, main, colour=TRUE){
  H <- max(node.depth.edgelength(phy))
  plot.phylo(phy, edge.width=3, edge.color="grey45", cex=1.1, label.offset=0.08*H, x.lim=c(0, H*1.3),
             y.lim=c(0.6, n+1.1))          # headroom for the trait-table column labels in panel 1
  xy <- get("last_plot.phylo", envir=.PlotPhyloEnv)
  if(colour){
    points(xy$xx[1:n], xy$yy[1:n], pch=21, bg=col_of(allv[1:n]), col="grey20", cex=2.2, lwd=1.3)
    im <- match(imp, phy$tip.label); points(xy$xx[im], xy$yy[im], pch=21, cex=3.1, col="firebrick", lwd=2.2)
    ni <- (n+1):(n+phy$Nnode); points(xy$xx[ni], xy$yy[ni], pch=23, bg=col_of(allv[ni]), col="grey20", cex=2.1, lwd=1.3)
  }
  title(main=main, cex.main=1.05, line=0.6); invisible(xy)
}
png("figures/Fig_method_flow.png", width=2600, height=900, res=200)
layout(matrix(1:4, nrow=1))
par(mar=c(1,1,3.2,1), xpd=NA)
xy <- draw_tree(tr, "1  Inputs: a dated phylogeny\nand a trait table with gaps", colour=FALSE)
x0 <- max(xy$xx)*1.28; w <- 0.28
for(j in 1:3) for(i in 1:n){ v <- obs[i, j+1]
  rect(x0+(j-1)*w, xy$yy[i]-0.32, x0+j*w, xy$yy[i]+0.32, col=if(is.na(v)) "grey88" else col_of(v), border="white")
  if(is.na(v)) text(x0+(j-0.5)*w, xy$yy[i], "?", cex=1) }
text(x0+(1:3-0.5)*w, max(xy$yy)+0.62, c("t1","t2","t3"), cex=0.85)
# panel 2: the fitted model, with the trait covariance it estimated
plot.new(); title(main="2  Fit a multivariate\nBrownian-motion model", cex.main=1.05, line=0.6)
cv <- tryCatch(fit$pars$phylocov, error=function(e) NULL)
if(!is.null(cv)){ cvn <- cv/max(abs(cv)); rb <- hcl.colors(101, "RdBu", rev=TRUE)
  for(i in 1:3) for(j in 1:3){ yt <- 0.74-(i-1)*0.13; rect(0.31+(j-1)*0.13, yt-0.13, 0.31+j*0.13, yt, col=rb[round(51+50*cvn[i,j])], border="white") }
  text(0.31+(1:3-0.5)*0.13, 0.78, c("t1","t2","t3"), cex=0.8); text(0.27, 0.74-(1:3-0.5)*0.13, c("t1","t2","t3"), cex=0.8, adj=1)
  text(0.5, 0.28, "estimated trait covariance", cex=0.85) }
draw_tree(tr,  "3  Reconstruct the phenotype at\nevery node; impute missing tips")
draw_tree(ttr, "4  Replace each branch by the\nphenotypic change along it")
dev.off()
cat("wrote figures/Fig_method_flow.png\n")

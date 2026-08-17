# Supplementary Fig. (PCA-reduction robustness): preferred-tool phase diagram (rate heterogeneity x
# sampling completeness, per functional-metric column) with one ROW per number of retained PCA axes,
# including no reduction (all 6 traits). Total pool = 6 traits so the no-PCA convex hull is tractable;
# the coverage axis is therefore coarse (6 levels), so the GAM uses a smaller basis in that dimension.
# Data: 15l -> tables/sim_three_way_pca_raw.csv. Output: figures/FigS_sim_phase_pca.png.

suppressMessages({ library(dplyr); library(ggplot2); library(mgcv); library(scales) })
source("R/palette.R")

tool_cols  <- pal_named("Time-scaled PD", "Trait-scaled PD", "Direct FD (measured)")
metric_lab <- c(fric = "Functional richness (FRic)", occbin = "Occupied functional bins", fd_dendro = "Dendrogram FD")
pca_lab <- c(`2` = "2 PCA axes", `3` = "3 PCA axes", `4` = "4 PCA axes (main analysis)", `6` = "No PCA (all 6 traits)")
row_ord <- unname(pca_lab)
clip <- function(x, lo = -1, hi = 2) pmin(pmax(x, lo), hi)
GLOBAL_XMAX <- 4.5

d <- read.csv("tables/sim_three_way_pca_raw.csv") %>%
  mutate(denom = auc_ceil - auc_random,
         st = clip((auc_time - auc_random)/denom), sr = clip((auc_trait - auc_random)/denom),
         sf = clip((auc_fd - auc_random)/denom))
d <- d[is.finite(d$st) & is.finite(d$sr) & is.finite(d$sf) & d$denom > 0, ]
d$row <- pca_lab[as.character(d$pca_axes)]

combos <- expand.grid(row = row_ord, metric = names(metric_lab), stringsAsFactors = FALSE)
G <- do.call(rbind, lapply(seq_len(nrow(combos)), function(k){
  ro <- combos$row[k]; mt <- combos$metric[k]
  dm <- d[d$row == ro & d$metric == mt, ]
  if(nrow(dm) < 30) return(NULL)
  xmax <- min(GLOBAL_XMAX, as.numeric(quantile(dm$rate_cv, 0.98)))
  grid <- expand.grid(rate_cv = seq(0, xmax, length.out = 160),
                      frac_measured = seq(min(dm$frac_measured), 1, length.out = 160))
  # coarse coverage axis (6 discrete levels), so use a smaller marginal basis for frac_measured
  fitp <- function(col){ f <- mgcv::gam(stats::reformulate("te(rate_cv, frac_measured, k = c(7, 5))", col), data = dm)
                         predict(f, grid, se.fit = TRUE) }
  pt <- fitp("st"); pr <- fitp("sr"); pf <- fitp("sf")
  P <- cbind(pt$fit, pr$fit, pf$fit); SE <- cbind(pt$se.fit, pr$se.fit, pf$se.fit); ix <- seq_len(nrow(P))
  o <- t(apply(P, 1, order, decreasing = TRUE))
  grid$winner    <- factor(c("Time-scaled PD","Trait-scaled PD","Direct FD (measured)")[max.col(P, ties.method = "first")], levels = names(tool_cols))
  grid$margin_z  <- (P[cbind(ix, o[,1])] - P[cbind(ix, o[,2])]) / sqrt(SE[cbind(ix, o[,1])]^2 + SE[cbind(ix, o[,2])]^2)
  grid$trait_lead <- P[,2] - pmax(P[,1], P[,3])
  grid$fd_lead    <- P[,3] - pmax(P[,1], P[,2])
  grid$row <- ro; grid$metric <- metric_lab[[mt]]
  grid
}))
G$row    <- factor(G$row,    levels = row_ord)
G$metric <- factor(G$metric, levels = unname(metric_lab))

p <- ggplot(G, aes(rate_cv, frac_measured)) +
  geom_raster(aes(fill = winner), alpha = 0.92) +
  geom_raster(data = subset(G, margin_z < 1), fill = "white", alpha = 0.45) +
  geom_contour(aes(z = trait_lead), breaks = 0, colour = "grey15", linewidth = 0.4) +
  geom_contour(aes(z = fd_lead),    breaks = 0, colour = "grey15", linewidth = 0.4) +
  facet_grid(row ~ metric) +
  scale_fill_manual(values = tool_cols, name = "Preferred tool", drop = FALSE) +
  scale_x_continuous(expand = c(0, 0), limits = c(0, GLOBAL_XMAX)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = "Trait-evolution rate heterogeneity (CV among branches)", y = "Functional traits measured",
       title = "PCA axes retained for functional diversity: rows 2, 3, 4, and no reduction (all 6 traits)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        plot.title = element_text(size = 10, face = "bold"),
        strip.background = element_rect(fill = "grey92"),
        strip.text.x = element_text(face = "bold", size = 9),
        strip.text.y = element_text(face = "bold", size = 8))

ggsave("figures/FigS_sim_phase_pca.png", p, width = 10, height = 10, dpi = 200)
ggsave("figures/FigS_sim_phase_pca.pdf", p, width = 10, height = 10)
cat("wrote figures/FigS_sim_phase_pca.png/.pdf\n")

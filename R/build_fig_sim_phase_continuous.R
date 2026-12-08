# Continuous Figure 2: inferred method-preference regions over rate heterogeneity (CV of among-branch
# rates, x) x trait sampling completeness (y), from the broad random sample (18c). For each functional
# metric we smooth each tool's surrogacy with a GAM tensor spline, take the preferred tool as the
# argmax of the fitted surfaces, and draw boundary curves where the leading two surfaces cross.
# Regions within ~1 SE of a tie are faded (boundary uncertainty). Real bird/mammal rate-CV (if
# tables/real_rate_cv.csv exists) is overlaid as vertical bands. Usage: Rscript <this> [tag]

suppressMessages({ library(dplyr); library(ggplot2); library(mgcv); library(scales) })
source("R/palette.R")

args <- commandArgs(trailingOnly = TRUE)
tag  <- if(length(args) >= 1) args[1] else "logn"
kval <- if(length(args) >= 2) as.integer(args[2]) else 7L    # GAM tensor-spline basis size (lower = smoother)
outtag <- if(kval == 7L) tag else sprintf("%s_k%d", tag, kval)
tool_cols <- pal_named("Time-scaled PD", "Trait-scaled PD", "Direct FD (measured)")
metric_lab <- c(fric = "Functional richness (FRic)", occbin = "Occupied functional bins", fd_dendro = "Dendrogram FD")
clip <- function(x, lo = -1, hi = 2) pmin(pmax(x, lo), hi)

d <- read.csv(sprintf("tables/sim_three_way_random_%s.csv", tag)) %>%
  mutate(denom = auc_ceil - auc_random,
         surr_time  = clip((auc_time  - auc_random) / denom),
         surr_trait = clip((auc_trait - auc_random) / denom),
         surr_fd    = clip((auc_fd    - auc_random) / denom))
d <- d[is.finite(d$surr_time) & is.finite(d$surr_trait) & is.finite(d$surr_fd) & d$denom > 0, ]

# fixed axis cap: covers the real data (CV ~1.6-3.2) plus the method transitions, and the high-CV
# extension (18e) makes this range data-supported. Beyond ~5 is biologically extreme and sparse.
xmax <- 5.5
grid <- expand.grid(rate_cv = seq(0, xmax, length.out = 200),
                    frac_measured = seq(min(d$frac_measured), 1, length.out = 200))
real <- if(file.exists("tables/real_rate_cv.csv")) read.csv("tables/real_rate_cv.csv") else NULL

panels <- lapply(names(metric_lab), function(mt){
  dm <- d[d$metric == mt, ]
  fitp <- function(col){ f <- mgcv::gam(stats::reformulate(sprintf("te(rate_cv, frac_measured, k = %d)", kval), col), data = dm)
                         predict(f, grid, se.fit = TRUE) }
  pt <- fitp("surr_time"); pr <- fitp("surr_trait"); pf <- fitp("surr_fd")
  P  <- cbind(time = pt$fit, trait = pr$fit, fd = pf$fit)
  SE <- cbind(pt$se.fit, pr$se.fit, pf$se.fit)
  wi <- max.col(P, ties.method = "first")
  ord <- t(apply(P, 1, order, decreasing = TRUE)); ix <- seq_len(nrow(P))
  gg <- grid
  gg$winner    <- factor(c("Time-scaled PD","Trait-scaled PD","Direct FD (measured)")[wi], levels = names(tool_cols))
  gg$margin_z  <- (P[cbind(ix, ord[,1])] - P[cbind(ix, ord[,2])]) / sqrt(SE[cbind(ix, ord[,1])]^2 + SE[cbind(ix, ord[,2])]^2)
  gg$trait_lead <- P[,"trait"] - pmax(P[,"time"], P[,"fd"])   # boundary of the trait-scaled region
  gg$fd_lead    <- P[,"fd"]    - pmax(P[,"time"], P[,"trait"]) # boundary of the direct-FD region
  gg$metric <- metric_lab[[mt]]
  gg
})
G <- do.call(rbind, panels); G$metric <- factor(G$metric, levels = unname(metric_lab))

p <- ggplot(G, aes(rate_cv, frac_measured)) +
  geom_raster(aes(fill = winner), alpha = 0.9) +
  geom_raster(data = subset(G, margin_z < 1), fill = "white", alpha = 0.45) +           # fade ambiguous
  geom_contour(aes(z = trait_lead), breaks = 0, colour = "grey15", linewidth = 0.5) +
  geom_contour(aes(z = fd_lead),    breaks = 0, colour = "grey15", linewidth = 0.5) +
  facet_wrap(~ metric) +
  scale_fill_manual(values = tool_cols, name = "Preferred tool", drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = "Trait-evolution rate heterogeneity (CV among branches)", y = "Functional traits measured") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey92"), strip.text = element_text(face = "bold", size = 9.5))

if(!is.null(real)){
  real <- real[real$rate_cv_mid <= xmax, , drop = FALSE]
  if(nrow(real)) p <- p +
    geom_rect(data = real, inherit.aes = FALSE, aes(xmin = rate_cv_lo, xmax = rate_cv_hi, ymin = -Inf, ymax = Inf),
              fill = "grey10", alpha = 0.10) +
    geom_vline(data = real, aes(xintercept = rate_cv_mid), linetype = "dotted", linewidth = 0.5, colour = "grey10") +
    geom_text(data = real, inherit.aes = FALSE, aes(x = rate_cv_mid, y = 0.04, label = taxon),
              angle = 90, hjust = 0, vjust = -0.3, size = 3, colour = "grey10")
}
ggsave(sprintf("figures/Fig_sim_phase_continuous_%s.png", outtag), p, width = 11, height = 4.6, dpi = 300)
ggsave(sprintf("figures/Fig_sim_phase_continuous_%s.pdf", outtag), p, width = 11, height = 4.6)
cat("wrote figures/Fig_sim_phase_continuous_", outtag, ".png/.pdf\n", sep = "")

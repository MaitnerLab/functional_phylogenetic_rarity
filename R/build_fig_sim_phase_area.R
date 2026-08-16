# Area-level (spatial) SI companion to Figure 2: inferred preferred-tool regions over rate
# heterogeneity (CV of among-branch rates, x) x trait sampling completeness (y), per functional
# metric, when four tools select GRID CELLS over simulated species ranges (15g): time-scaled PD,
# trait-scaled PD, direct functional diversity (measured), and a strict species-richness selection.
# The richness tool is the baseline that exposes the richness confound on representation-type metrics.
# Same GAM-smoothed argmax / boundary construction and palette as the main continuous Fig 2. Real
# bird/mammal rate-CV overlaid if tables/real_rate_cv.csv exists. Usage: Rscript <this> [k]

suppressMessages({ library(dplyr); library(ggplot2); library(mgcv); library(scales) })
source("R/palette.R")

args <- commandArgs(trailingOnly = TRUE)
kval <- if(length(args) >= 1) as.integer(args[1]) else 7L
tool_cols <- pal_named("Time-scaled PD", "Trait-scaled PD", "Direct FD (measured)", richness_lab = "Species richness")
tool_names <- names(tool_cols)
metric_lab <- c(fric = "Functional richness (FRic)", occbin = "Occupied functional bins", fd_dendro = "Dendrogram FD")
clip <- function(x, lo = -1, hi = 2) pmin(pmax(x, lo), hi)

d <- read.csv("tables/sim_three_way_area_raw.csv") %>%
  mutate(denom = auc_ceil - auc_random,
         surr_time  = clip((auc_time  - auc_random) / denom),
         surr_trait = clip((auc_trait - auc_random) / denom),
         surr_fd    = clip((auc_fd    - auc_random) / denom),
         surr_rich  = clip((auc_rich  - auc_random) / denom))
d <- d[is.finite(d$surr_time) & is.finite(d$surr_trait) & is.finite(d$surr_fd) & is.finite(d$surr_rich) & d$denom > 0, ]

xmax <- 4.5
grid <- expand.grid(rate_cv = seq(0, xmax, length.out = 200),
                    frac_measured = seq(min(d$frac_measured), 1, length.out = 200))
real <- if(file.exists("tables/real_rate_cv.csv")) read.csv("tables/real_rate_cv.csv") else NULL

panels <- lapply(names(metric_lab), function(mt){
  dm <- d[d$metric == mt, ]
  fitp <- function(col){ f <- mgcv::gam(stats::reformulate(sprintf("te(rate_cv, frac_measured, k = %d)", kval), col), data = dm)
                         predict(f, grid, se.fit = TRUE) }
  pt <- fitp("surr_time"); pr <- fitp("surr_trait"); pf <- fitp("surr_fd"); prc <- fitp("surr_rich")
  P  <- cbind(pt$fit, pr$fit, pf$fit, prc$fit)          # columns aligned to tool_names
  SE <- cbind(pt$se.fit, pr$se.fit, pf$se.fit, prc$se.fit)
  ord <- t(apply(P, 1, order, decreasing = TRUE)); ix <- seq_len(nrow(P))
  gg <- grid
  gg$winner   <- factor(tool_names[max.col(P, ties.method = "first")], levels = tool_names)
  gg$margin_z <- (P[cbind(ix, ord[,1])] - P[cbind(ix, ord[,2])]) / sqrt(SE[cbind(ix, ord[,1])]^2 + SE[cbind(ix, ord[,2])]^2)
  # each tool's "lead" over the best of the other three; its zero contour traces that region's border
  for(k in seq_len(4)) gg[[paste0("lead", k)]] <- P[, k] - apply(P[, -k, drop = FALSE], 1, max)
  gg$metric <- metric_lab[[mt]]
  gg
})
G <- do.call(rbind, panels); G$metric <- factor(G$metric, levels = unname(metric_lab))

p <- ggplot(G, aes(rate_cv, frac_measured)) +
  geom_raster(aes(fill = winner), alpha = 0.9) +
  geom_raster(data = subset(G, margin_z < 1), fill = "white", alpha = 0.45) +           # fade ambiguous
  geom_contour(aes(z = lead1), breaks = 0, colour = "grey15", linewidth = 0.4) +
  geom_contour(aes(z = lead2), breaks = 0, colour = "grey15", linewidth = 0.4) +
  geom_contour(aes(z = lead3), breaks = 0, colour = "grey15", linewidth = 0.4) +
  geom_contour(aes(z = lead4), breaks = 0, colour = "grey15", linewidth = 0.4) +
  facet_wrap(~ metric) +
  scale_fill_manual(values = tool_cols, name = "Preferred tool", drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = "Trait-evolution rate heterogeneity (CV among branches)", y = "Functional traits measured",
       title = "Area-level (spatial) prioritization: cells selected over simulated species ranges") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        plot.title = element_text(size = 10, face = "bold"),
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
ggsave("figures/FigS_sim_phase_area.png", p, width = 11, height = 4.6, dpi = 300)
ggsave("figures/FigS_sim_phase_area.pdf", p, width = 11, height = 4.6)
cat("wrote figures/FigS_sim_phase_area.png/.pdf\n")

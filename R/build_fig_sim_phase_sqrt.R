# Four-tool version of the continuous Figure 2 phase diagram: identical axes and machinery to
# R/build_fig_sim_phase_continuous.R, with a fourth arm, greedy max-PD on a SQUARE-ROOT-transformed
# dated tree. Under Brownian motion expected Euclidean phenotypic change grows with the square root
# of branch duration rather than linearly (Letten & Cornwell 2015), so this arm tests whether
# correcting the functional form alone, with no trait data, is enough to make a dated tree competitive.
# Reads tables/sim_three_way_random_sqrt.csv, written by 18m_sim_three_way_sqrt.R.
# Usage: Rscript R/build_fig_sim_phase_sqrt.R [tag] [k]

suppressMessages({ library(dplyr); library(ggplot2); library(mgcv); library(scales) })
source("R/palette.R")

args <- commandArgs(trailingOnly = TRUE)
tag  <- if(length(args) >= 1) args[1] else "sqrt"
kval <- if(length(args) >= 2) as.integer(args[2]) else 7L
outtag <- if(kval == 7L) tag else sprintf("%s_k%d", tag, kval)

tool_lab <- c(time = "Time-scaled PD", time_sqrt = "Time-scaled PD, square-root",
              trait = "Trait-scaled PD", fd = "Direct FD (measured)")
tool_cols <- setNames(unname(PAL[c("time", "time_sqrt", "trait", "functional")]), unname(tool_lab))
metric_lab <- c(fric = "Functional richness (FRic)", occbin = "Occupied functional bins",
                fd_dendro = "Dendrogram FD")
clip <- function(x, lo = -1, hi = 2) pmin(pmax(x, lo), hi)

d <- read.csv(sprintf("tables/sim_three_way_random_%s.csv", tag)) %>%
  mutate(denom = auc_ceil - auc_random,
         surr_time      = clip((auc_time      - auc_random) / denom),
         surr_time_sqrt = clip((auc_time_sqrt - auc_random) / denom),
         surr_trait     = clip((auc_trait     - auc_random) / denom),
         surr_fd        = clip((auc_fd        - auc_random) / denom))
d <- d[is.finite(d$surr_time) & is.finite(d$surr_time_sqrt) & is.finite(d$surr_trait) &
       is.finite(d$surr_fd) & d$denom > 0, ]

xmax <- 5.5
grid <- expand.grid(rate_cv = seq(0, xmax, length.out = 200),
                    frac_measured = seq(min(d$frac_measured), 1, length.out = 200))
real <- if(file.exists("tables/real_rate_cv.csv")) read.csv("tables/real_rate_cv.csv") else NULL

panels <- lapply(names(metric_lab), function(mt){
  dm <- d[d$metric == mt, ]
  fitp <- function(col){
    f <- mgcv::gam(stats::reformulate(sprintf("te(rate_cv, frac_measured, k = %d)", kval), col), data = dm)
    predict(f, grid, se.fit = TRUE)
  }
  ps <- lapply(c("surr_time", "surr_time_sqrt", "surr_trait", "surr_fd"), fitp)
  P  <- do.call(cbind, lapply(ps, function(z) z$fit))
  SE <- do.call(cbind, lapply(ps, function(z) z$se.fit))
  colnames(P) <- colnames(SE) <- names(tool_lab)
  wi  <- max.col(P, ties.method = "first")
  ord <- t(apply(P, 1, order, decreasing = TRUE)); ix <- seq_len(nrow(P))
  gg <- grid
  gg$winner   <- factor(unname(tool_lab)[wi], levels = unname(tool_lab))
  gg$margin_z <- (P[cbind(ix, ord[, 1])] - P[cbind(ix, ord[, 2])]) /
                 sqrt(SE[cbind(ix, ord[, 1])]^2 + SE[cbind(ix, ord[, 2])]^2)
  # boundary contours: the lead of each tool over the best of the others
  for (tl in names(tool_lab))
    gg[[paste0("lead_", tl)]] <- P[, tl] - apply(P[, setdiff(names(tool_lab), tl), drop = FALSE], 1, max)
  gg$metric <- metric_lab[[mt]]
  gg
})
G <- do.call(rbind, panels); G$metric <- factor(G$metric, levels = unname(metric_lab))

p <- ggplot(G, aes(rate_cv, frac_measured)) +
  geom_raster(aes(fill = winner), alpha = 0.9) +
  geom_raster(data = subset(G, margin_z < 1), fill = "white", alpha = 0.45) +
  geom_contour(aes(z = lead_trait),     breaks = 0, colour = "grey15", linewidth = 0.5) +
  geom_contour(aes(z = lead_fd),        breaks = 0, colour = "grey15", linewidth = 0.5) +
  geom_contour(aes(z = lead_time_sqrt), breaks = 0, colour = "grey15", linewidth = 0.5) +
  facet_wrap(~ metric) +
  scale_fill_manual(values = tool_cols, name = "Preferred tool", drop = FALSE) +
  scale_x_continuous(expand = c(0, 0)) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = "Trait-evolution rate heterogeneity (CV among branches)",
       y = "Functional traits measured") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 9.5)) +
  guides(fill = guide_legend(nrow = 2))

if(!is.null(real)){
  real <- real[real$rate_cv_mid <= xmax, , drop = FALSE]
  if(nrow(real)) p <- p +
    geom_rect(data = real, inherit.aes = FALSE,
              aes(xmin = rate_cv_lo, xmax = rate_cv_hi, ymin = -Inf, ymax = Inf),
              fill = "grey10", alpha = 0.10) +
    geom_vline(data = real, aes(xintercept = rate_cv_mid), linetype = "dotted",
               linewidth = 0.5, colour = "grey10") +
    geom_text(data = real, inherit.aes = FALSE, aes(x = rate_cv_mid, y = 0.04, label = taxon),
              angle = 90, hjust = 0, vjust = -0.3, size = 3, colour = "grey10")
}
ggsave(sprintf("figures/Fig_sim_phase_sqrt_%s.png", outtag), p, width = 11, height = 5.0, dpi = 300)
ggsave(sprintf("figures/Fig_sim_phase_sqrt_%s.pdf", outtag), p, width = 11, height = 5.0)
cat("wrote figures/Fig_sim_phase_sqrt_", outtag, ".png/.pdf\n", sep = "")

# area of the plane won by each tool, per metric, and how the square-root arm changes the picture
area <- G %>% group_by(metric, winner) %>% summarise(share = n(), .groups = "drop") %>%
  group_by(metric) %>% mutate(share = round(share / sum(share), 3)) %>% ungroup()
cat("\nshare of the plotted plane won by each tool:\n"); print(as.data.frame(area), row.names = FALSE)
cat("\nper-point win share (raw, unsmoothed):\n")
tools <- c("surr_time", "surr_time_sqrt", "surr_trait", "surr_fd")
w <- tools[max.col(as.matrix(d[, tools]), ties.method = "first")]
print(round(prop.table(table(w)), 3))
cat("\nsqrt(time) beats plain time in", round(mean(d$surr_time_sqrt > d$surr_time), 3), "of points\n")

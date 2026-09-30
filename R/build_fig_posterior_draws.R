# SI figure for "Species without trait records": point predictions (pipeline) versus joint
# posterior draws (traittree::scale_branches_multidimensional_with_variation), from
# 29_posterior_draw_sensitivity.R. One row per class, three panels:
#   (a) terminal branch length under posterior draws against elapsed time, measured vs unmeasured
#       species: unmeasured species get zero under point predictions but their expected change
#       under draws, which tracks the square root of time
#   (b) per-species evolutionary distinctiveness (ED), point predictions against posterior draws
#   (c) functional uniqueness against ED under both treatments (and the dated tree), with r
suppressMessages({ library(dplyr); library(ggplot2); library(patchwork) })
source("R/palette.R")
sp <- bind_rows(lapply(c("mammals", "birds")[file.exists(sprintf("tables/posterior_draw_sensitivity_%s_species.csv", c("mammals", "birds")))],
                       function(tx) read.csv(sprintf("tables/posterior_draw_sensitivity_%s_species.csv", tx)))) %>%
  mutate(taxon = factor(tools::toTitleCase(taxon), c("Mammals", "Birds")), status = ifelse(measured, "trait record", "no trait record"))   # mammals first, as elsewhere
col_status <- c("trait record" = "grey55", "no trait record" = "#FF4FA3")
th <- theme_bw(base_size = 9) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", strip.background = element_blank())

pa <- ggplot(sp, aes(term_time, term_draw_mean, colour = status)) +
  geom_point(size = 0.5, alpha = 0.35) + facet_wrap(~ taxon, scales = "free", ncol = 1) +
  scale_colour_manual(values = col_status, name = NULL) + scale_x_log10() + scale_y_log10() +
  labs(x = "terminal branch, elapsed time (Myr)", y = "terminal branch, posterior draws (mean phenotypic change)") + th
pb <- ggplot(sp, aes(ed_point, ed_draw, colour = status)) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey40") + geom_point(size = 0.5, alpha = 0.35) +
  facet_wrap(~ taxon, scales = "free", ncol = 1) + scale_colour_manual(values = col_status, name = NULL) +
  labs(x = "ED, point predictions (pipeline)", y = "ED, mean over posterior draws") + th
long <- sp %>% select(taxon, species, status, fu, ed_time, ed_point, ed_draw) %>%
  tidyr::pivot_longer(c(ed_time, ed_point, ed_draw), names_to = "tree", values_to = "ed") %>%
  mutate(tree = factor(tree, c("ed_time", "ed_point", "ed_draw"), c("dated tree", "trait-scaled, point predictions", "trait-scaled, posterior draws"))) %>%
  group_by(taxon, tree) %>% mutate(ed_z = as.numeric(scale(ed))) %>% ungroup()
rr <- long %>% group_by(taxon, tree) %>% summarise(r = cor(fu, ed), .groups = "drop") %>%
  mutate(lab = sprintf("r = %.2f", r), vj = 1.3 + 1.3 * (as.integer(tree) - 1))   # one line per tree, stacked from the top
col_tree <- c("dated tree" = "#006D77", "trait-scaled, point predictions" = "#FF4FA3", "trait-scaled, posterior draws" = "#9D4EDD")
pc <- ggplot(long, aes(ed_z, fu, colour = tree)) + geom_point(size = 0.4, alpha = 0.25) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.7) +
  geom_text(data = rr, aes(x = -Inf, y = Inf, label = lab, colour = tree, vjust = vj), hjust = -0.1, size = 2.8, show.legend = FALSE) +
  facet_wrap(~ taxon, scales = "free", ncol = 1) + scale_colour_manual(values = col_tree, name = NULL) +
  labs(x = "evolutionary distinctiveness (z-score within class and tree)", y = "functional uniqueness") + th +
  guides(colour = guide_legend(nrow = 3, override.aes = list(size = 2, alpha = 1)))
fig <- (pa | pb | pc) + plot_annotation(tag_levels = "a")
ggsave("figures/FigS_posterior_draws.png", fig, width = 12, height = 7.5, dpi = 200)
ggsave("figures/FigS_posterior_draws.pdf", fig, width = 12, height = 7.5)
cat("wrote figures/FigS_posterior_draws.png/.pdf\n")

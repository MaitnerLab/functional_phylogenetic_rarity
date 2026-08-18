# Key simulation figure: phase diagram of WHERE each surrogate wins, over evolutionary rate variation
# (sigma) x trait sampling density (fraction of the functional space measured). Two rows contrast the
# evaluation target: (top) the SAMPLED traits only, (bottom) the FULL functional space INCLUDING the
# unmeasured/missing traits. Fill = trait-scaled minus time-scaled surrogacy (AUC difference); label =
# % of replicates in which trait-scaling wins; heavy outline = time-scaling wins the majority of reps.
# The contrast shows trait-scaling captures even unmeasured traits WHENEVER rates vary (sigma > 0);
# only under a strict clock (sigma = 0) do the missing traits become uninformative and the edge fades.
# Data: tables/sim_incomplete_traits_summary.csv (18_sim_incomplete_traits.R). Title lives in caption.

library(ggplot2); library(dplyr); library(scales)
source("R/palette.R")

s <- read.csv("tables/sim_incomplete_traits_summary.csv") %>%
  mutate(metric = recode(metric,
           fric = "Functional richness (FRic)",
           occbin = "Occupied functional bins",
           fd_dendro = "Dendrogram FD"),
         metric = factor(metric, levels = c("Functional richness (FRic)",
                                            "Occupied functional bins", "Dendrogram FD")),
         eval = recode(eval,
           measured = "Evaluated on measured traits",
           full = "Evaluated on full space (incl. unmeasured)"),
         eval = factor(eval, levels = c("Evaluated on measured traits",
                                        "Evaluated on full space (incl. unmeasured)")),
         pct_measured = paste0(round(n_measured / 8 * 100), "%"),
         pct_measured = factor(pct_measured, levels = c("25%", "50%", "100%")),
         sigma_f = factor(sigma))

p <- ggplot(s, aes(sigma_f, pct_measured, fill = trait_minus_time)) +
  geom_tile(colour = "grey40", linewidth = 0.3) +
  geom_tile(data = filter(s, pct_trait_win < 50),
            colour = "black", linewidth = 1.1, fill = NA) +
  geom_text(aes(label = sprintf("%d%%", round(pct_trait_win))), size = 3, colour = "grey15") +
  facet_grid(eval ~ metric) +
  scale_fill_gradient2(low = PAL_DIV$low, mid = PAL_DIV$mid, high = PAL_DIV$high, midpoint = 0,
                       limits = c(-0.7, 0.7), oob = scales::squish,
                       name = "Trait-scaled\nadvantage\n(AUC diff.)") +
  labs(x = expression("Evolutionary rate variation  ("*sigma*")"),
       y = "Functional traits measured") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 9.5),
        legend.title = element_text(size = 9))

ggsave("superseded/figures/Fig_sim_phase.png", p, width = 11, height = 6, dpi = 300)
ggsave("superseded/figures/Fig_sim_phase.pdf", p, width = 11, height = 6)
cat("wrote superseded/figures/Fig_sim_phase.png/.pdf\n")

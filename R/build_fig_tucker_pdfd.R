# SI figure: PD-vs-FD convergence as the number of traits grows, time-scaled vs trait-scaled trees,
# across levels of rate heterogeneity. Reproduces Tucker et al. (2018) for the time-scaled tree under
# near-clock evolution and shows the convergence stalls under rate heterogeneity while the trait-scaled
# tree keeps tracking FD. Data: 15k -> tables/tucker_pdfd_raw.csv. Output: figures/FigS_tucker_pdfd.png.

suppressMessages({ library(dplyr); library(tidyr); library(ggplot2); library(scales) })
source("R/palette.R")

d <- read.csv("tables/tucker_pdfd_raw.csv")

# facet label per sigma, annotated with the mean realised rate CV
cvlab <- d %>% group_by(sigma) %>% summarise(cv = mean(rate_cv), .groups = "drop") %>%
  mutate(lab = ifelse(sigma == 0, "σ = 0 (clock)",
                      sprintf("σ = %.1f  (CV ≈ %.1f)", sigma, cv)))
d <- left_join(d, cvlab, by = "sigma")

agg <- d %>% group_by(sigma, lab, n_traits) %>%
  summarise(time_m = mean(cor_time_fd),  time_se = sd(cor_time_fd)/sqrt(n()),
            trait_m = mean(cor_trait_fd), trait_se = sd(cor_trait_fd)/sqrt(n()), .groups = "drop")
long <- bind_rows(
  transmute(agg, sigma, lab, n_traits, tool = "Time-scaled",  m = time_m,  se = time_se),
  transmute(agg, sigma, lab, n_traits, tool = "Trait-scaled", m = trait_m, se = trait_se))
long$lab  <- factor(long$lab, levels = cvlab$lab[order(cvlab$sigma)])
tool_cols <- pal_named("Time-scaled", "Trait-scaled")
long$tool <- factor(long$tool, levels = names(tool_cols))

p <- ggplot(long, aes(n_traits, m, colour = tool, fill = tool)) +
  geom_ribbon(aes(ymin = m - se, ymax = m + se), colour = NA, alpha = 0.18) +
  geom_line(linewidth = 0.9) + geom_point(size = 1.6) +
  facet_wrap(~ lab, nrow = 1) +
  scale_colour_manual(values = tool_cols, name = NULL, aesthetics = c("colour","fill")) +
  scale_x_continuous(trans = "log2", breaks = c(1,2,4,8,16,32,64,128)) +
  labs(x = "Number of traits", y = "PD-FD correlation across communities",
       title = "Phylogenetic diversity converges on functional diversity with more traits, but only for time-scaled trees under near-clock evolution",
       subtitle = "Mean ± SE over 20 replicate trees, 500 communities each") +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        plot.title = element_text(size = 10, face = "bold"), plot.subtitle = element_text(size = 8.5),
        strip.background = element_rect(fill = "grey92"), strip.text = element_text(face = "bold", size = 9))

ggsave("figures/FigS_tucker_pdfd.png", p, width = 11, height = 4.2, dpi = 300)
ggsave("figures/FigS_tucker_pdfd.pdf", p, width = 11, height = 4.2)
cat("wrote figures/FigS_tucker_pdfd.png/.pdf\n")

# Build the trait-coverage figure: the empirical counterpart of Figure 2's coverage axis.
# For every subset of k measured traits, how well does each tool recover a species' TRUE functional
# distinctiveness (uniqueness over the FULL trait set)?
#   violet  measured traits only
#   teal    time-scaled evolutionary distinctiveness
#   pink    trait-scaled evolutionary distinctiveness (traits carried on the tree)
# Reads tables/leave_k_out_surrogacy_raw.csv, written by 21_leave_k_out_surrogacy.R.
suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)})
source("R/palette.R")

raw <- read_csv("tables/leave_k_out_surrogacy_raw.csv", show_col_types = FALSE)

labs3 <- c(r_traits = "Measured traits only",
           r_time_ed = "Time-scaled tree",
           r_trait_ed = "Trait-scaled tree")

long <- raw %>%
  select(taxon, k, n_traits_total, all_of(names(labs3))) %>%
  pivot_longer(all_of(names(labs3)), names_to = "tool", values_to = "r") %>%
  mutate(tool = factor(labs3[tool], levels = unname(labs3)),
         panel = sprintf("%s (%d traits, %s species)",
                         tools::toTitleCase(taxon), n_traits_total,
                         format(raw$n_species[match(taxon, raw$taxon)], big.mark = ",")))

band <- long %>% group_by(panel, tool, k) %>%
  summarise(mid = mean(r), lo = quantile(r, 0.1), hi = quantile(r, 0.9), .groups = "drop")

# crossover: the smallest coverage at which measured traits overtake the trait-scaled tree
cross <- band %>% select(panel, tool, k, mid) %>%
  pivot_wider(names_from = tool, values_from = mid) %>%
  group_by(panel) %>%
  summarise(k_cross = { i <- which(`Measured traits only` > `Trait-scaled tree`)
                        if (length(i)) min(k[i]) else NA_real_ }, .groups = "drop")

pal3 <- setNames(unname(PAL[c("functional", "time", "trait")]), unname(labs3))

p <- ggplot(band, aes(k, mid, color = tool, fill = tool)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  geom_vline(data = cross, aes(xintercept = k_cross), linetype = "dotted",
             colour = "grey40", na.rm = TRUE) +
  facet_wrap(~panel, nrow = 1, scales = "free_x") +
  scale_color_manual(values = pal3) + scale_fill_manual(values = pal3) +
  scale_x_continuous(breaks = seq(1, max(band$k), 1)) +
  labs(x = "Number of traits measured",
       y = "Correlation with true functional distinctiveness",
       colour = NULL, fill = NULL) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank())

ggsave("figures/Fig_leave_k_out.png", p, width = 9, height = 4.2, dpi = 300)
ggsave("figures/Fig_leave_k_out.pdf", p, width = 9, height = 4.2)
cat("wrote figures/Fig_leave_k_out.png and .pdf\n")
print(as.data.frame(cross), row.names = FALSE)

# Key simulation figure (3-way): which of three prioritization tools is preferred across the parameter
# space of evolutionary rate variation (sigma) x trait sampling density. Tools: time-scaled PD,
# trait-scaled PD, and direct FD (greedy on the MEASURED functional metric). Winner of a cell = the
# tool most often best at capturing the TRUE full functional space (highest full-space AUC). Tile
# colour = modal winner; label + opacity = win share (how consistently that tool wins; ~33% = 3-way
# toss-up). Data: tables/sim_three_way_summary_<tag>.csv (18b_sim_three_way.R). Title in caption.
# Usage: Rscript R/build_fig_sim_phase3.R [tag]

library(ggplot2); library(dplyr)
source("R/palette.R")

tag <- commandArgs(trailingOnly = TRUE); tag <- if(length(tag)) tag[1] else "full"
tool_cols <- pal_named("Time-scaled PD", "Trait-scaled PD", "Direct FD (measured)")

s <- read.csv(sprintf("tables/sim_three_way_summary_%s.csv", tag)) %>%
  mutate(metric = recode(metric,
           fric = "Functional richness (FRic)",
           occbin = "Occupied functional bins",
           fd_dendro = "Dendrogram FD"),
         metric = factor(metric, levels = c("Functional richness (FRic)",
                                            "Occupied functional bins", "Dendrogram FD")),
         winner = recode(modal, time = "Time-scaled PD", trait = "Trait-scaled PD",
                         fd = "Direct FD (measured)"),
         winner = factor(winner, levels = names(tool_cols)),
         pctm = paste0(round(n_measured / 8 * 100), "%"),
         pctm = factor(pctm, levels = unique(pctm[order(n_measured)])),
         sigma_f = factor(sigma))

p <- ggplot(s, aes(sigma_f, pctm)) +
  geom_tile(aes(fill = winner, alpha = win_share), colour = "grey30", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%d%%", round(win_share * 100))), size = 2.9, colour = "grey10") +
  facet_wrap(~ metric) +
  scale_fill_manual(values = tool_cols, name = "Preferred tool", drop = FALSE) +
  scale_alpha(range = c(0.45, 1), guide = "none") +
  labs(x = expression("Evolutionary rate variation  ("*sigma*")"),
       y = "Functional traits measured") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 9.5),
        legend.position = "bottom", legend.title = element_text(size = 9))

ggsave(sprintf("superseded/figures/Fig_sim_phase3_%s.png", tag), p, width = 11, height = 4.2, dpi = 300)
ggsave(sprintf("superseded/figures/Fig_sim_phase3_%s.pdf", tag), p, width = 11, height = 4.2)
cat("wrote superseded/figures/Fig_sim_phase3_", tag, ".png/.pdf\n", sep = "")

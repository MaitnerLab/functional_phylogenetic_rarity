# Which description of functional difference is preferred depends on the OBJECTIVE.
#
# Identical simulations, identical arms, scored two ways against the same complete trait space:
#   accumulation - area under the curve of functional diversity captured as species are added by
#                  greedy complementarity (what reserve selection and surrogacy actually ask)
#   ranking      - correlation between an arm's nearest-neighbour distinctiveness and
#                  nearest-neighbour uniqueness in the complete trait space (what EDGE-like and
#                  FUSE-like uses ask)
# Only the functional form of the objective differs, so any difference between the panels is caused
# by the question rather than by the data.
#
# The two blend arms are tuned by CROSS-VALIDATION, each choosing its own mixing weight from the
# measured traits alone (Methods). An earlier version scored both at a fixed weight of 0.25, which
# confounded the choice of phylogenetic component with the choice of weight: the dated and the
# rescaled component do not prefer the same weight, so whichever the fixed value happened to suit
# won. At a fixed 0.25 the rescaled component appeared better in about 88 percent of scenarios;
# letting each blend choose its own weight removes most of that gap, and the real mammal data
# (24_blend_component_comparison.R) favours the dated component under either rule. Tuning is what a
# practitioner can actually do, so it is what the figure now shows.
# Reads tables/sim_three_way_random_metriccv2.csv (18m, uniform-CV design, 250 points, n_total 16).
suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(readr)})
source("R/palette.R")

d <- read_csv("tables/sim_three_way_random_metriccv2.csv", show_col_types = FALSE)

arms <- tibble::tribble(
  ~arm,               ~auc,                     ~corr,                    ~lab,
  "traits",           "auc_fd",                 "corr_fd",                "Measured traits",
  "time",             "auc_time",               "corr_time",              "Dated tree",
  "time_sqrt",        "auc_time_sqrt",          "corr_time_sqrt",         "Dated tree, square-root",
  "blend_dated",      "auc_blend_cv_time",      "corr_blend_cv_time",     "Blend, dated tree",
  "blend_rescaled",   "auc_blend_cv_trait",     "corr_blend_cv_trait",    "Blend, rescaled tree",
  "trait",            "auc_trait",              "corr_trait",             "Trait-scaled tree")

pal <- setNames(unname(PAL[c("functional", "time", "time_sqrt", "blend", "blend", "trait")]), arms$lab)
pal[["Blend, rescaled tree"]] <- "#8FA8E8"     # lighter blue: same family as the dated-tree blend
lev <- arms$lab

# winner per replicate under each objective; accumulation is surrogacy-scaled so arms are comparable
score <- function(cols, surrogacy) {
  m <- as.matrix(d[, cols])
  if (surrogacy) m <- (m - d$auc_random) / (d$auc_ceil - d$auc_random)
  ok <- is.finite(rowSums(m)) & (!surrogacy | (d$auc_ceil - d$auc_random) > 0)
  tibble(frac_measured = d$frac_measured[ok],
         winner = factor(arms$lab[max.col(m[ok, , drop = FALSE], ties.method = "first")], levels = lev))
}

bins <- c(0, 0.25, 0.5, 0.75, 1.001)
labs <- c("<25%", "25-50%", "50-75%", ">75%")
G <- bind_rows(
  score(arms$auc,  TRUE)  %>% mutate(objective = "Accumulate diversity\n(complementarity, surrogacy)"),
  score(arms$corr, FALSE) %>% mutate(objective = "Rank species\n(distinctiveness)")) %>%
  mutate(cov = cut(frac_measured, bins, labels = labs, include.lowest = TRUE)) %>%
  count(objective, cov, winner, .drop = FALSE) %>%
  group_by(objective, cov) %>% mutate(share = n / sum(n)) %>% ungroup() %>%
  filter(!is.na(cov))

p <- ggplot(G, aes(cov, share, fill = winner)) +
  geom_col(width = 0.75) +
  facet_wrap(~objective, nrow = 1) +
  scale_fill_manual(values = pal, name = NULL, drop = FALSE) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), expand = c(0, 0)) +
  labs(x = "Functional traits measured",
       y = "Share of simulated scenarios in which each is preferred") +
  theme_bw(base_size = 11) +
  theme(legend.position = "right", panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold", size = 9.5)) +
  guides(fill = guide_legend(ncol = 1))

ggsave("figures/Fig_objectives.png", p, width = 9.2, height = 4.2, dpi = 300)
ggsave("figures/Fig_objectives.pdf", p, width = 9.2, height = 4.2)
cat("wrote figures/Fig_objectives.png/.pdf\n")

print(as.data.frame(G %>% group_by(objective, winner) %>%
        summarise(share = round(sum(n) / sum(G$n) * 2, 3), .groups = "drop") %>%
        pivot_wider(names_from = objective, values_from = share)), row.names = FALSE)

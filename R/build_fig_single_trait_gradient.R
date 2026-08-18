# SI figure: sensitivity of the latitudinal PD/PDI gradient to WHICH single trait rescales the tree.
# For each taxon and each individual trait, the tree was rescaled by that one trait (20 reps) and the
# slope of z-scored PD (and raw PDI) on distance from the equator was recomputed (15_single_trait_
# gradient.R -> tables/single_trait_gradient_slopes.csv). Points are the single-trait slopes; dashed
# blue line = time-scaled baseline, solid red line = all-traits (unique) trait-scaled baseline, both
# from the main analysis (tables/latitude_gradient_slopes.csv). Shows the poleward PDI shift is not
# driven by any one trait.

library(dplyr); library(tidyr); library(ggplot2)
source("R/palette.R")

pretty_trait <- function(x) gsub("_", " ", gsub("\\.", " ", x))

raw <- read.csv("tables/single_trait_gradient_slopes.csv")
# error bars = +/- 1 SD of the slope across the 20 posterior trees (tree-to-tree spread). The 95% CI
# of the mean is ~4x smaller (< point size), so we show the SD; both are small (slopes are robust).
if(!("PD_sd" %in% names(raw))){ raw$PD_sd <- NA_real_; raw$PDI_sd <- NA_real_ }
st <- raw %>%
  transmute(taxon, trait,
            `PD (z-scored)_slope` = PD_slope, `PD (z-scored)_sd` = PD_sd,
            `PDI_slope` = PDI_slope,          `PDI_sd` = PDI_sd) %>%
  pivot_longer(-c(taxon, trait), names_to = c("metric", ".value"), names_sep = "_(?=slope$|sd$)") %>%
  mutate(taxon = tools::toTitleCase(taxon), trait = pretty_trait(trait),
         lo = slope - sd, hi = slope + sd)

# baseline reference slopes with across-tree SD (computed per rep in compute_baseline_gradient_byrep.R,
# identically to the single-trait dots). Fall back to the tree-averaged point estimates (no band) if absent.
ref_lvls <- c("Time-scaled", "Trait-scaled (all traits)")
if(file.exists("tables/baseline_gradient_slopes.csv")){
  base <- read.csv("tables/baseline_gradient_slopes.csv") %>%
    pivot_longer(-c(taxon, ref), names_to = c("metric", ".value"), names_sep = "_(?=mean$|sd$)") %>%
    transmute(taxon = tools::toTitleCase(taxon),
              metric = recode(metric, PD = "PD (z-scored)", PDI = "PDI"),
              reference = factor(ref, levels = ref_lvls), value = mean, sd = sd)
} else {
  base <- read.csv("tables/latitude_gradient_slopes.csv") %>%
    filter(trait_set == "unique") %>%
    transmute(taxon = tools::toTitleCase(taxon),
              `PD (z-scored)_Time-scaled`  = PD_time,  `PD (z-scored)_Trait-scaled (all traits)` = PD_trait,
              `PDI_Time-scaled`            = PDI_time, `PDI_Trait-scaled (all traits)`           = PDI_trait) %>%
    pivot_longer(-taxon, names_to = c("metric", "reference"), names_sep = "_", values_to = "value") %>%
    mutate(reference = factor(reference, levels = ref_lvls), sd = NA_real_)
}

# order traits within each taxon by PDI slope (traits are unique per taxon, so one global factor,
# arranged taxon then slope, orders each facet correctly under scales = "free")
lev <- st %>% filter(metric == "PDI") %>% arrange(taxon, slope) %>% pull(trait) %>% unique()
st$trait <- factor(st$trait, levels = lev)

ref_col <- pal_named("Time-scaled", "Trait-scaled (all traits)", fd_lab = NULL)
p <- ggplot(st, aes(slope, trait)) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  # +/- 1 SD across-tree band for each baseline (fill), then the mean line
  geom_rect(data = subset(base, !is.na(sd)), inherit.aes = FALSE,
            aes(xmin = value - sd, xmax = value + sd, fill = reference), ymin = -Inf, ymax = Inf, alpha = 0.15) +
  geom_vline(data = base, aes(xintercept = value, colour = reference, linetype = reference), linewidth = 0.7) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.3, colour = PAL[["trait"]], na.rm = TRUE) +
  geom_point(size = 2.2, colour = PAL[["trait"]]) +
  facet_grid(taxon ~ metric, scales = "free", space = "free_y") +
  scale_colour_manual(values = ref_col, name = "Baseline") +
  scale_fill_manual(values = ref_col, name = "Baseline") +
  scale_linetype_manual(values = c("Time-scaled" = "dashed", "Trait-scaled (all traits)" = "solid"), name = "Baseline") +
  labs(x = "Slope of diversity vs distance from equator", y = NULL) +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92"),
        strip.text = element_text(face = "bold"), legend.position = "bottom")

ggsave("figures/FigS_single_trait_gradient.png", p, width = 10, height = 6.5, dpi = 300)
ggsave("figures/FigS_single_trait_gradient.pdf", p, width = 10, height = 6.5)
cat("wrote figures/FigS_single_trait_gradient.png/.pdf\n")

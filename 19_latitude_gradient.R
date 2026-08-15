# Latitudinal diversity gradient (main-text Fig 4 / Results R4). Uses the per-cell PD/PDI rasters
# (spatial_data/output/pd_and_fd_tidy, 100 replicate trees), aggregates the mean per cell, maps each
# cell to its absolute distance from the equator, and regresses phylogenetic diversity (PD, z-scored
# per method as in the original analysis) and the richness-standardized index (PDI) on that distance
# for the time-scaled and trait-scaled trees. Writes slope table + a latitude-gradient figure.

library(arrow); library(dplyr); library(tidyr); library(terra); library(ggplot2)

template <- rast("spatial_data/template/template.tif")

cell_distance <- function(cells){                # absolute distance from equator, in 1000 km
  xy <- xyFromCell(template, cells)
  ll <- project(vect(xy, crs = crs(template)), "EPSG:4326")
  abs(geom(ll)[, "y"]) * 111.32 / 1000
}

agg_cells <- function(taxon, trait_set){
  open_dataset(file.path("spatial_data/output/pd_and_fd_tidy", paste0(trait_set, "_traits"), taxon)) %>%
    group_by(cell) %>%
    summarise(pd_time = mean(pd_time), pdi_time = mean(pdi_time),
              pd_trait = mean(pd_trait), pdi_trait = mean(pdi_trait), .groups = "drop") %>%
    collect() %>% mutate(taxon = taxon, trait_set = trait_set, dist = cell_distance(cell))
}

combos <- expand.grid(taxon = c("mammals","birds"), trait_set = c("unique","shared"), stringsAsFactors = FALSE)
dat <- do.call(rbind, Map(agg_cells, combos$taxon, combos$trait_set))

# z-score PD per method within each taxon x trait_set (PDI already richness-standardized)
dat <- dat %>% group_by(taxon, trait_set) %>%
  mutate(pd_time_z = scale(pd_time)[,1], pd_trait_z = scale(pd_trait)[,1]) %>% ungroup()

slope <- function(y, x) unname(coef(lm(y ~ x))[2])
r2    <- function(y, x) summary(lm(y ~ x))$r.squared
slopes <- dat %>% group_by(taxon, trait_set) %>% summarise(
  PD_time  = slope(pd_time_z, dist),  PD_trait  = slope(pd_trait_z, dist),
  PDI_time = slope(pdi_time, dist),   PDI_trait = slope(pdi_trait, dist),
  PD_time_r2 = r2(pd_time_z, dist),   PD_trait_r2 = r2(pd_trait_z, dist),
  PDI_time_r2 = r2(pdi_time, dist),   PDI_trait_r2 = r2(pdi_trait, dist), .groups = "drop")
write.csv(slopes, "tables/latitude_gradient_slopes.csv", row.names = FALSE)
print(as.data.frame(slopes), digits = 3)

# --- figure: PD (z) and PDI vs distance from equator, time vs trait, unique trait set ------------
plt <- dat %>% filter(trait_set == "unique") %>%
  transmute(taxon, dist,
            `PD (z-scored)` = pd_time_z, PDI = pdi_time, scale = "Time-scaled",
            PD2 = pd_trait_z, PDI2 = pdi_trait) %>%
  { bind_rows(
      transmute(., taxon, dist, metric = "PD (z-scored)", value = `PD (z-scored)`, scale = "Time-scaled"),
      transmute(., taxon, dist, metric = "PDI",           value = PDI,            scale = "Time-scaled"),
      transmute(., taxon, dist, metric = "PD (z-scored)", value = PD2,            scale = "Trait-scaled"),
      transmute(., taxon, dist, metric = "PDI",           value = PDI2,           scale = "Trait-scaled")) }
plt$taxon <- factor(plt$taxon, levels = c("mammals","birds"))

p <- ggplot(plt, aes(dist, value, colour = scale)) +
  geom_point(alpha = 0.07, size = 0.5) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 1) +
  facet_grid(metric ~ taxon, scales = "free_y") +
  scale_colour_manual(values = c("Time-scaled" = "#2c7fb8", "Trait-scaled" = "#d7301f")) +
  labs(x = "Distance from equator (1000 km)", y = NULL, colour = NULL) +
  theme_bw(base_size = 11) + theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey95"))
ggsave("figures/Fig4_latitude_gradient.png", p, width = 8, height = 5.6, dpi = 300)
ggsave("figures/Fig4_latitude_gradient.pdf", p, width = 8, height = 5.6)
cat("\nwrote figures/Fig4_latitude_gradient.png/.pdf and tables/latitude_gradient_slopes.csv\n")

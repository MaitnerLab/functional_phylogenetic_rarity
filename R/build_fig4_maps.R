# Figure 4 / SI maps. Spatial comparison of time- vs trait-scaled phylogenetic diversity (PD) and
# the richness-standardized index (PDI), mammals + birds, unique trait sets.
#   Difference maps (both directions available): PD is standardized (scale, center=FALSE) before
#     differencing because time and trait PD are in different units; PDI is already comparable so is
#     differenced raw.
#   Raw maps (for the SI): standardized PD and raw PDI, time and trait separately.

library(arrow); library(dplyr); library(terra); library(sf); library(ggplot2); library(tidyterra); library(patchwork)
source("R/palette.R")

template <- rast("spatial_data/template/template.tif"); values(template) <- NA
land <- st_read("spatial_data/countries/gadm_land_1km_buffer.gpkg", quiet = TRUE)

agg <- function(taxon) open_dataset(file.path("spatial_data/output/pd_and_fd_tidy/unique_traits", taxon)) %>%
  group_by(cell) %>% summarise(pd_time = mean(pd_time), pd_trait = mean(pd_trait),
                               pdi_time = mean(pdi_time), pdi_trait = mean(pdi_trait), .groups = "drop") %>% collect()
DAT <- setNames(lapply(c("mammals","birds"), agg), c("mammals","birds"))
rz  <- function(df, col){ r <- template; r[df$cell] <- df[[col]]; r }

base_map <- function(r, fillscale, title) ggplot() +
  geom_spatraster(data = r, na.rm = TRUE) + fillscale +
  geom_sf(data = land, fill = "transparent", colour = "grey30", linewidth = 0.12) +
  ggtitle(title) + theme_void(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, size = 11), legend.key.height = unit(0.7, "cm"))

# --- difference maps (direction = "trait_minus_time" or "time_minus_trait") ---
diff_map <- function(taxon, metric, direction = "trait_minus_time"){
  d <- DAT[[taxon]]
  if(metric == "pd"){ a <- terra::scale(rz(d,"pd_trait"), center=FALSE); b <- terra::scale(rz(d,"pd_time"), center=FALSE) }
  else               { a <- rz(d,"pdi_trait");                            b <- rz(d,"pdi_time") }
  dr <- if(direction == "trait_minus_time") a - b else b - a
  lab <- if(direction == "trait_minus_time") bquote(.(toupper(metric))[trait] - .(toupper(metric))[time])
         else                                bquote(.(toupper(metric))[time] - .(toupper(metric))[trait])
  fs <- scale_fill_gradient2(low=PAL_DIV$low, mid=PAL_DIV$mid, high=PAL_DIV$high, midpoint=0,
                             na.value="transparent", name=lab)
  base_map(dr, fs, tools::toTitleCase(taxon))
}
save_diff <- function(metric, direction, file){
  p <- (diff_map("mammals",metric,direction) | diff_map("birds",metric,direction))
  ggsave(file, p, width = 11, height = 3.4, dpi = 300)
}
save_diff("pd",  "trait_minus_time", "figures/Fig4_pd_diff_trait-time.png")
save_diff("pd",  "time_minus_trait", "figures/Fig4_pd_diff_time-trait.png")
save_diff("pdi", "trait_minus_time", "figures/Fig4_pdi_diff_trait-time.png")
save_diff("pdi", "time_minus_trait", "figures/Fig4_pdi_diff_time-trait.png")

# --- raw maps for the SI (standardized PD; raw PDI), time and trait ---
raw_map <- function(taxon, col, kind){
  d <- DAT[[taxon]]
  if(kind == "pd"){ r <- terra::scale(rz(d,col), center=FALSE)
    fs <- scale_fill_viridis_c(na.value="transparent", name=NULL, option="magma", direction=-1) }
  else            { r <- rz(d,col)   # PDI is signed: use a canned colourblind-safe diverging (ColorBrewer
                                       # RdBu) centred at 0 so the sign reads correctly
    fs <- scale_fill_gradient2(low="#2166AC", mid="#F7F7F7", high="#B2182B", midpoint=0,
                               na.value="transparent", name=NULL) }
  ttl <- paste0(tools::toTitleCase(taxon), ": ", toupper(sub("_.*","",col)),
                " (", sub(".*_","",col), ")")
  base_map(r, fs, ttl)
}
raw_grid <- (raw_map("mammals","pd_time","pd")  | raw_map("mammals","pd_trait","pd")  |
             raw_map("birds","pd_time","pd")     | raw_map("birds","pd_trait","pd")) /
            (raw_map("mammals","pdi_time","pdi") | raw_map("mammals","pdi_trait","pdi") |
             raw_map("birds","pdi_time","pdi")   | raw_map("birds","pdi_trait","pdi"))
ggsave("figures/FigS_raw_pd_pdi_maps.png", raw_grid, width = 15, height = 5.2, dpi = 300)

cat("wrote PD/PDI difference maps (both directions) and figures/FigS_raw_pd_pdi_maps.png\n")

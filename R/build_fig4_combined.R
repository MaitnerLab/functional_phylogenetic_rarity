# Combined Figure 4: (top) trait - time difference maps of PD and PDI, and (bottom) PD and PDI
# against distance from the equator, for mammals and birds (unique trait sets). Assembles the map
# and gradient panels into one multi-panel figure.

library(arrow); library(dplyr); library(tidyr); library(terra); library(sf); library(ggplot2)
library(tidyterra); library(patchwork)
source("R/palette.R")

template <- rast("spatial_data/template/template.tif"); values(template) <- NA
land <- st_read("spatial_data/countries/gadm_land_1km_buffer.gpkg", quiet = TRUE)
cell_distance <- function(cells){ xy <- xyFromCell(template, cells)
  ll <- project(vect(xy, crs = crs(template)), "EPSG:4326"); abs(geom(ll)[, "y"]) * 111.32 / 1000 }
agg <- function(taxon){ open_dataset(file.path("spatial_data/output/pd_and_fd_tidy/unique_traits", taxon)) %>%
  group_by(cell) %>% summarise(pd_time=mean(pd_time), pd_trait=mean(pd_trait),
                               pdi_time=mean(pdi_time), pdi_trait=mean(pdi_trait), .groups="drop") %>%
  collect() %>% mutate(dist = cell_distance(cell)) }
DAT <- setNames(lapply(c("mammals","birds"), agg), c("mammals","birds"))
rz <- function(df,col){ r<-template; r[df$cell]<-df[[col]]; r }
cols <- pal_named("Time-scaled", "Trait-scaled", fd_lab = NULL)

diff_map <- function(taxon, metric, show_title=FALSE){
  d <- DAT[[taxon]]
  if(metric=="pd"){ dr <- terra::scale(rz(d,"pd_trait"),center=FALSE) - terra::scale(rz(d,"pd_time"),center=FALSE)
                    lab <- expression(PD[trait]-PD[time]) }
  else            { dr <- rz(d,"pdi_trait") - rz(d,"pdi_time"); lab <- expression(PDI[trait]-PDI[time]) }
  ggplot() + geom_spatraster(data=dr, na.rm=TRUE) +
    geom_sf(data=land, fill="transparent", colour="grey30", linewidth=0.1) +
    scale_fill_gradient2(low=PAL_DIV$low, mid=PAL_DIV$mid, high=PAL_DIV$high, midpoint=0,
                         na.value="transparent", name=lab) +
    ggtitle(if(show_title) tools::toTitleCase(taxon) else NULL) + theme_void(base_size=10) +
    theme(plot.title=element_text(hjust=0.5, size=15, face="bold"), legend.key.width=unit(0.35,"cm"),
          legend.key.height=unit(0.5,"cm"), legend.title=element_text(size=8), legend.text=element_text(size=7))
}
scat <- function(taxon, metric, legend = FALSE){
  d <- DAT[[taxon]]
  if(metric=="pd"){ dd <- transmute(d, dist, `Time-scaled`=as.numeric(scale(pd_time)), `Trait-scaled`=as.numeric(scale(pd_trait))); yl <- "PD (z-scored)" }
  else            { dd <- transmute(d, dist, `Time-scaled`=pdi_time, `Trait-scaled`=pdi_trait); yl <- "PDI" }
  dl <- pivot_longer(dd, c(`Time-scaled`,`Trait-scaled`), names_to="scale", values_to="value")
  ggplot(dl, aes(dist, value, colour = scale)) +
    geom_point(alpha = 0.05, size = 0.3) + geom_smooth(method = "lm", se = FALSE, linewidth = 0.9) +
    scale_colour_manual(values=cols) +
    labs(x="Distance from equator (1000 km)", y=yl, colour=NULL) +
    theme_bw(base_size=10) + theme(panel.grid.minor=element_blank(),
          legend.position = if(legend) "bottom" else "none")
}

combined <- (diff_map("mammals","pd", show_title=TRUE) | diff_map("birds","pd", show_title=TRUE)) /
            (diff_map("mammals","pdi") | diff_map("birds","pdi")) /
            (scat("mammals","pd")  | scat("birds","pd")) /
            (scat("mammals","pdi") | scat("birds","pdi", legend=TRUE)) +
  plot_annotation(tag_levels="A") & theme(plot.tag = element_text(size=11, face="bold"))

ggsave("figures/Fig4_combined.png", combined, width=9.5, height=11, dpi=300)
ggsave("figures/Fig4_combined.pdf", combined, width=9.5, height=11)
cat("wrote figures/Fig4_combined.png/.pdf\n")

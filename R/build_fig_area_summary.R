# Figure: area-level surrogacy summary with a species-richness baseline and across-replicate error
# bars (main-text Fig 6 option). Points = mean surrogacy over 100 replicate trees; bars = +/- 1 SD.
# Per-replicate values: FRic/occbin recomputed from the script-12 curve parquets; dendrogram-FD and
# endemism from the script-13/14 per-rep rds caches. Unique trait sets. Writes the plotted data too.

library(ggplot2); library(dplyr); library(tidyr); library(arrow)
source("R/palette.R")
source("R/get_aucs.R")

ts <- "unique"; taxa <- c("mammals","birds")

## --- per-rep FRic / occbin surrogacy from the script-12 parquets ----------
fric_occbin <- do.call(rbind, lapply(taxa, function(tx){
  base <- file.path("surrogacy_area", tx, ts)
  reps <- readr::parse_number(list.files(file.path(base, "random_area")))
  ordd <- c(random="random_area", time="max_pd_time_area", trait="max_pd_trait_area",
            fric="max_fric_area", occbin="max_occbin_area")
  A <- function(od, i, m){ d <- as.data.frame(read_parquet(file.path(base, ordd[[od]], paste0(ordd[[od]], i, ".gz.parquet"))))
                           .trapz_auc(d$area_frac, d[[m]]) }
  do.call(rbind, lapply(reps, function(i){
    out <- NULL
    for(m in c("fric","occbin")){
      r <- A("random", i, m); ceil <- A(m, i, m); den <- ceil - r
      out <- rbind(out,
        data.frame(taxon=tx, metric=ifelse(m=="fric","FRic","Occbin"), iteration=i,
                   time=(A("time",i,m)-r)/den, trait=(A("trait",i,m)-r)/den, richness=NA_real_))
    }
    out
  }))
}))

## --- per-rep dendrogram-FD (script 13 rds) --------------------------------
dendro <- do.call(rbind, lapply(taxa, function(tx){
  fs <- list.files(file.path("surrogacy_area_dendrofd", tx, ts), pattern="\\.rds$", full.names=TRUE)
  do.call(rbind, lapply(fs, function(f){ r <- readRDS(f)
    data.frame(taxon=tx, metric="Dendrogram FD", iteration=r$iteration,
               time=r$surrogacy_time_for_fd, trait=r$surrogacy_trait_for_fd, richness=r$surrogacy_richness_for_fd) }))
}))

## --- per-rep endemism hotspot + representation (script 12 rds) ------------
endem <- do.call(rbind, lapply(taxa, function(tx){
  fs <- list.files(file.path("surrogacy_area_endemism", tx, ts), pattern="\\.rds$", full.names=TRUE)
  do.call(rbind, lapply(fs, function(f){ r <- readRDS(f)
    rbind(data.frame(taxon=tx, metric="Endemism (hotspot)", iteration=NA, time=r$hot_time, trait=r$hot_trait, richness=r$hot_rich),
          data.frame(taxon=tx, metric="Endemism (repr.)",   iteration=NA, time=r$rep_time, trait=r$rep_trait, richness=r$rep_rich)) }))
}))

per_rep <- bind_rows(fric_occbin, dendro, endem) %>%
  pivot_longer(c(time, trait, richness), names_to="Prioritization", values_to="surrogacy") %>%
  filter(!is.na(surrogacy))

dat <- per_rep %>% group_by(taxon, metric, Prioritization) %>%
  summarise(mean=mean(surrogacy), sd=sd(surrogacy), n=dplyr::n(), .groups="drop")
write.csv(dat, "tables/fig_area_summary_data.csv", row.names=FALSE)

dat$metric <- factor(dat$metric, levels=c("FRic","Occbin","Endemism (hotspot)","Dendrogram FD","Endemism (repr.)"))
dat$group  <- factor(ifelse(dat$metric %in% c("FRic","Occbin","Endemism (hotspot)"),
                            "Functional extent / distinctiveness","Richness-like representation"),
                     levels=c("Functional extent / distinctiveness","Richness-like representation"))
dat$Prioritization <- factor(recode(dat$Prioritization, time="Time-scaled PD", trait="Trait-scaled PD", richness="Species richness"),
                             levels=c("Time-scaled PD","Trait-scaled PD","Species richness"))
dat$taxon <- factor(dat$taxon, levels=c("mammals","birds"))

cols <- pal_named("Time-scaled PD", "Trait-scaled PD", fd_lab = NULL, richness_lab = "Species richness")
pd <- position_dodge(width=0.55)
p <- ggplot(dat, aes(metric, mean, colour=Prioritization, group=Prioritization)) +
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=0.25, position=pd, linewidth=0.5) +
  geom_point(size=2.8, position=pd) +
  facet_grid(taxon ~ group, scales="free_x", space="free_x") +
  scale_colour_manual(values=cols) +
  coord_cartesian(ylim=c(0.4, 1.02)) +
  labs(x=NULL, y="Surrogacy for functional diversity (mean +/- SD over 100 trees)", colour=NULL) +
  theme_bw(base_size=11) +
  theme(legend.position="bottom", strip.background=element_rect(fill="grey95"),
        axis.text.x=element_text(angle=20, hjust=1), panel.grid.minor=element_blank())
ggsave("figures/Fig6_area_summary.png", p, width=9, height=5.4, dpi=300)
ggsave("figures/Fig6_area_summary.pdf", p, width=9, height=5.4)
cat("wrote figures/Fig6_area_summary.png/.pdf and tables/fig_area_summary_data.csv\n")

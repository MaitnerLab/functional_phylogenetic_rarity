# SI figure: area-level surrogacy summary across BOTH trait sets (shared + unique), with a
# species-richness baseline and across-replicate error bars. Companion to main-text Fig 6
# (R/build_fig_area_summary.R), which shows the unique trait sets only.
# Points = mean surrogacy over 100 replicate trees; bars = +/- 1 SD. Same per-replicate sources as
# Fig 6: script-12 curve parquets (FRic/occbin), script-13/14 rds caches (dendrogram FD, endemism).
library(ggplot2); library(dplyr); library(tidyr); library(arrow)
source("R/palette.R"); source("R/get_aucs.R")

taxa <- c("mammals","birds"); tsets <- c("shared","unique")
grid <- expand.grid(taxon = taxa, ts = tsets, stringsAsFactors = FALSE)

fric_occbin <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g){
  tx <- grid$taxon[g]; ts <- grid$ts[g]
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
      out <- rbind(out, data.frame(taxon=tx, trait_set=ts, metric=ifelse(m=="fric","FRic","Occbin"),
                                   time=(A("time",i,m)-r)/den, trait=(A("trait",i,m)-r)/den, richness=NA_real_))
    }
    out
  }))
}))

dendro <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g){
  tx <- grid$taxon[g]; ts <- grid$ts[g]
  fs <- list.files(file.path("surrogacy_area_dendrofd", tx, ts), pattern="[.]rds$", full.names=TRUE)
  do.call(rbind, lapply(fs, function(f){ r <- readRDS(f)
    data.frame(taxon=tx, trait_set=ts, metric="Dendrogram FD",
               time=r$surrogacy_time_for_fd, trait=r$surrogacy_trait_for_fd, richness=r$surrogacy_richness_for_fd) }))
}))

endem <- do.call(rbind, lapply(seq_len(nrow(grid)), function(g){
  tx <- grid$taxon[g]; ts <- grid$ts[g]
  fs <- list.files(file.path("surrogacy_area_endemism", tx, ts), pattern="[.]rds$", full.names=TRUE)
  do.call(rbind, lapply(fs, function(f){ r <- readRDS(f)
    rbind(data.frame(taxon=tx, trait_set=ts, metric="Endemism (hotspot)", time=r$hot_time, trait=r$hot_trait, richness=r$hot_rich),
          data.frame(taxon=tx, trait_set=ts, metric="Endemism (repr.)",   time=r$rep_time, trait=r$rep_trait, richness=r$rep_rich)) }))
}))

per_rep <- bind_rows(fric_occbin, dendro, endem) %>%
  pivot_longer(c(time, trait, richness), names_to="Prioritization", values_to="surrogacy") %>%
  filter(!is.na(surrogacy))

dat <- per_rep %>% group_by(taxon, trait_set, metric, Prioritization) %>%
  summarise(mean=mean(surrogacy), sd=sd(surrogacy), n=dplyr::n(), .groups="drop")
write.csv(dat, "tables/fig_si_area_summary_data.csv", row.names=FALSE)

dat$metric <- factor(dat$metric, levels=c("FRic","Occbin","Endemism (hotspot)","Dendrogram FD","Endemism (repr.)"))
dat$group  <- factor(ifelse(dat$metric %in% c("FRic","Occbin","Endemism (hotspot)"),
                            "Functional extent / distinctiveness","Richness-like representation"),
                     levels=c("Functional extent / distinctiveness","Richness-like representation"))
dat$Prioritization <- factor(recode(dat$Prioritization, time="Time-scaled PD", trait="Trait-scaled PD", richness="Species richness"),
                             levels=c("Time-scaled PD","Trait-scaled PD","Species richness"))
dat$row <- factor(paste0(dat$taxon, "\n", dat$trait_set, " traits"),
                  levels=c("mammals\nshared traits","mammals\nunique traits","birds\nshared traits","birds\nunique traits"))

cols <- pal_named("Time-scaled PD", "Trait-scaled PD", fd_lab = NULL, richness_lab = "Species richness")
pd <- position_dodge(width=0.55)
p <- ggplot(dat, aes(metric, mean, colour=Prioritization, group=Prioritization)) +
  geom_errorbar(aes(ymin=mean-sd, ymax=mean+sd), width=0.25, position=pd, linewidth=0.5) +
  geom_point(size=2.6, position=pd) +
  facet_grid(row ~ group, scales="free_x", space="free_x") +
  scale_colour_manual(values=cols) +
  coord_cartesian(ylim=c(0.4, 1.05)) +
  labs(x=NULL, y="Surrogacy for functional diversity (mean +/- SD over 100 trees)", colour=NULL) +
  theme_bw(base_size=11) +
  theme(legend.position="bottom", strip.background=element_rect(fill="grey95"),
        strip.text.y=element_text(angle=0),
        axis.text.x=element_text(angle=20, hjust=1), panel.grid.minor=element_blank())
ggsave("figures/FigS_area_summary_traitsets.png", p, width=9.5, height=9, dpi=300)
ggsave("figures/FigS_area_summary_traitsets.pdf", p, width=9.5, height=9)
cat("wrote figures/FigS_area_summary_traitsets.png/.pdf and tables/fig_si_area_summary_data.csv\n")

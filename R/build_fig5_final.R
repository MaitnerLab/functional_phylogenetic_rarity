# Build the FINAL Fig 5 set for the conservation result, plus its SI companions and a table.
#
#   MAIN  figures/Fig5_prioritization.{png,pdf}
#         -> functional uniqueness vs evolutionary distinctiveness (time- vs trait-scaled),
#            unique (taxon-specific) traits, both taxa. This is the one panel a number
#            cannot make: the trait-scaled line is visibly steeper than the time-scaled line.
#
#   TABLE tables/ed_fu_correlations.csv
#         -> every correlation the figures used to show, for both taxa x {unique, shared}:
#            ED(trait) vs ED(time), and functional uniqueness vs ED on each tree.
#
#   SI    figures/FigS_ed_reshuffle.{png,pdf}  -> ED(trait) vs ED(time) scatter (priorities reshuffle), unique traits
#         figures/FigS_shared_edfu.{png,pdf}   -> the full two-panel figure for the SHARED trait set
#
# Data source: tables/full_edfu.csv (built by R/compute_full_edfu.R) -- FULL tree, all tips,
# imputed traits, NO occurrence/spatial filter, for both trait sets and both taxa. Non-spatial
# comparisons use every species regardless of range-data availability.
suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork); library(readr)})
source("R/palette.R")

# ---------- load both trait sets into one long frame with a trait_set column ----------
full_d <- read.csv("tables/full_edfu.csv")
full_d$taxon <- factor(full_d$taxon, levels=c("Mammals","Birds"))
unique_d <- full_d %>% filter(trait_set=="unique")
shared_d <- full_d %>% filter(trait_set=="shared")

# ---------- correlation table ----------
corr_tbl <- bind_rows(unique_d, shared_d) %>%
  group_by(trait_set, taxon) %>%
  summarise(n_species     = sum(complete.cases(ed_trait, ed_time, fu)),
            r_ED_trait_time = cor(ed_trait, ed_time, use="complete.obs"),
            r_FU_ED_trait   = cor(fu, ed_trait, use="complete.obs"),
            r_FU_ED_time    = cor(fu, ed_time, use="complete.obs"),
            .groups="drop") %>%
  mutate(across(starts_with("r_"), ~round(.x, 3))) %>%
  arrange(desc(trait_set), taxon)
write.csv(corr_tbl, "tables/ed_fu_correlations.csv", row.names=FALSE)
cat("wrote tables/ed_fu_correlations.csv\n"); print(as.data.frame(corr_tbl))

# ---------- reusable panels ----------
# panel B: functional uniqueness vs standardized ED, time vs trait
panel_fu <- function(d, tag=NULL){
  dl <- d %>% pivot_longer(c(ed_trait,ed_time), names_to="tree", values_to="ed") %>%
    mutate(tree=recode(tree, ed_trait="Trait-scaled", ed_time="Time-scaled")) %>%
    group_by(taxon,tree) %>% mutate(ed_z=as.numeric(scale(ed))) %>% ungroup()
  ann <- dl %>% group_by(taxon,tree) %>%
    summarise(lab=sprintf("%s: r = %.2f", tree[1], cor(ed,fu,use="complete.obs")), .groups="drop") %>%
    group_by(taxon) %>% mutate(y=max(dl$fu,na.rm=TRUE)*c(1,0.9)[row_number()]) %>% ungroup()
  ggplot(dl, aes(ed_z, fu, colour=tree))+
    geom_point(alpha=0.08, size=0.4)+
    geom_smooth(method="lm", se=FALSE, linewidth=0.9)+
    geom_text(data=ann, aes(x=-Inf, y=y, label=lab), hjust=-0.05, size=3.5, show.legend=FALSE)+
    facet_wrap(~taxon, scales="free_y")+
    scale_colour_manual(values=pal_named("Time-scaled","Trait-scaled", fd_lab=NULL))+
    labs(x="Evolutionary distinctiveness (standardized)", y="Functional uniqueness", colour=NULL, tag=tag)+
    theme_bw(base_size=11)+ theme(legend.position="bottom")
}
# panel A: ED(trait) vs ED(time)
panel_reshuffle <- function(d, tag=NULL){
  ann <- d %>% group_by(taxon) %>%
    summarise(lab=sprintf("r = %.2f", cor(ed_trait,ed_time,use="complete.obs")),
              y=max(ed_trait,na.rm=TRUE), .groups="drop")
  ggplot(d, aes(ed_time, ed_trait))+
    geom_point(alpha=0.12, size=0.5, colour="#1f78b4")+
    geom_smooth(method="lm", se=FALSE, colour="black", linewidth=0.6)+
    geom_text(data=ann, aes(x=-Inf, y=y, label=lab), hjust=-0.15, vjust=1, size=3.6)+
    facet_wrap(~taxon, scales="free")+
    labs(x="Time-scaled evolutionary distinctiveness", y="Trait-scaled evolutionary\ndistinctiveness", tag=tag)+
    theme_bw(base_size=11)
}

# ---------- MAIN Fig 5: functional-uniqueness panel, unique traits ----------
# one panel per class so the journal's panel letters (a mammals, b birds) can be used in the legend
main5 <- (panel_fu(unique_d %>% filter(taxon=="Mammals")) | (panel_fu(unique_d %>% filter(taxon=="Birds")) + labs(y=NULL))) +
  plot_layout(guides="collect") + plot_annotation(tag_levels="a") & theme(legend.position="bottom")
ggsave("figures/Fig5_prioritization.png", main5, width=9, height=4.2, dpi=200)
ggsave("figures/Fig5_prioritization.pdf", main5, width=9, height=4.2)
cat("wrote figures/Fig5_prioritization.{png,pdf}\n")

# ---------- SI: ED reshuffle (unique) ----------
si_reshuffle <- panel_reshuffle(unique_d) + plot_annotation(title="Evolutionary distinctiveness reshuffles between time- and trait-scaled trees")
ggsave("figures/FigS_ed_reshuffle.png", si_reshuffle, width=9, height=4.2, dpi=200)
ggsave("figures/FigS_ed_reshuffle.pdf", si_reshuffle, width=9, height=4.2)
cat("wrote figures/FigS_ed_reshuffle.{png,pdf}\n")

# ---------- SI: full two-panel figure for the SHARED trait set ----------
si_shared <- (panel_reshuffle(shared_d, tag="a") / panel_fu(shared_d, tag="b")) +
  plot_layout(heights=c(1,1.1)) +
  plot_annotation(title="Shared traits only (body mass, litter/clutch size)")
ggsave("figures/FigS_shared_edfu.png", si_shared, width=9, height=7.6, dpi=200)
ggsave("figures/FigS_shared_edfu.pdf", si_shared, width=9, height=7.6)
cat("wrote figures/FigS_shared_edfu.{png,pdf}\n")

cat("DONE Fig5 final set\n")

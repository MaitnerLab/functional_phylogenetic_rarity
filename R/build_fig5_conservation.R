# Build Fig 5 (conservation prioritization) from per-species novelty tables (both taxa).
#  a: trait-scaled vs time-scaled evolutionary distinctiveness (priorities reshuffle)
#  b: functional uniqueness vs evolutionary distinctiveness, time- vs trait-scaled
#     (trait-scaled ED tracks functional uniqueness far better)
suppressMessages({library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/palette.R")

read_nov <- function(path, taxon){
  read.csv(path) %>% transmute(taxon=taxon, species,
    ed_trait=ed_trait_mean, ed_time=ed_time_mean, fu=fu_mean)
}
d <- bind_rows(read_nov("tables/mean_mammal_novelty.csv","Mammals"),
               read_nov("tables/mean_bird_novelty.csv","Birds"))
d$taxon <- factor(d$taxon, levels=c("Mammals","Birds"))

lab_r <- function(x,y) sprintf("r = %.2f", cor(x,y,use="complete.obs"))

# ---- a: ED(trait) vs ED(time) ----
ann_a <- d %>% group_by(taxon) %>%
  summarise(lab=lab_r(ed_trait, ed_time),
            x=quantile(ed_time,.05,na.rm=TRUE), y=max(ed_trait,na.rm=TRUE), .groups="drop")
p_a <- ggplot(d, aes(ed_time, ed_trait))+
  geom_point(alpha=0.12, size=0.5, colour="#1f78b4")+
  geom_smooth(method="lm", se=FALSE, colour="black", linewidth=0.6)+
  geom_text(data=ann_a, aes(x,y,label=lab), hjust=0, vjust=1, size=3.6)+
  facet_wrap(~taxon, scales="free")+
  labs(x="Time-scaled evolutionary distinctiveness",
       y="Trait-scaled evolutionary\ndistinctiveness", tag="a")+
  theme_bw(base_size=11)

# ---- b: functional uniqueness vs ED, time vs trait (ED standardized within taxon x tree) ----
dl <- d %>% pivot_longer(c(ed_trait,ed_time), names_to="tree", values_to="ed") %>%
  mutate(tree=recode(tree, ed_trait="Trait-scaled", ed_time="Time-scaled")) %>%
  group_by(taxon, tree) %>% mutate(ed_z=as.numeric(scale(ed))) %>% ungroup()
ann_b <- dl %>% group_by(taxon, tree) %>%
  summarise(lab=sprintf("%s: r = %.2f", tree[1], cor(ed, fu, use="complete.obs")), .groups="drop") %>%
  group_by(taxon) %>% mutate(y=max(dl$fu,na.rm=TRUE)*c(1,0.9)[row_number()]) %>% ungroup()
p_b <- ggplot(dl, aes(ed_z, fu, colour=tree))+
  geom_point(alpha=0.08, size=0.4)+
  geom_smooth(method="lm", se=FALSE, linewidth=0.8)+
  geom_text(data=ann_b, aes(x=-Inf, y=y, label=lab), hjust=-0.05, size=3.4, show.legend=FALSE)+
  facet_wrap(~taxon, scales="free_y")+
  scale_colour_manual(values=pal_named("Time-scaled","Trait-scaled", fd_lab=NULL))+
  labs(x="Evolutionary distinctiveness (standardized)",
       y="Functional uniqueness", colour=NULL, tag="b")+
  theme_bw(base_size=11)+ theme(legend.position="bottom")

fig5 <- p_a / p_b + plot_layout(heights=c(1,1.1))
ggsave("figures/Fig5_prioritization.png", fig5, width=9, height=7.5, dpi=150)
ggsave("figures/Fig5_prioritization.pdf", fig5, width=9, height=7.5)
cat("wrote figures/Fig5_prioritization.png / .pdf\n")

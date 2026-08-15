# Build Fig 3 (surrogacy): FD accumulation curves + surrogacy scores, birds + mammals.
# Reads the per-taxon x trait-set curve parquets and surrogacy_output.RDS under surrogacy/.
suppressMessages({library(arrow); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)})
source("R/palette.R")

sets <- expand.grid(taxon=c("mammals","birds"), traitset=c("shared","unique"),
                    stringsAsFactors=FALSE)
curves <- c(random_fd="Random", max_fd="Maximum FD",
            max_pd_time="Max PD (time-scaled)", max_pd_trait="Max PD (trait-scaled)")

# ---- 3a: mean accumulation curves (fraction of species vs fraction of total FD) ----
acc <- NULL
for(i in seq_len(nrow(sets))){
  tax <- sets$taxon[i]; ts <- sets$traitset[i]
  base <- file.path("surrogacy", tax, ts)
  per <- lapply(names(curves), function(cv){
    open_dataset(file.path(base, cv)) %>% group_by(n_species) %>%
      summarise(FD=mean(FD, na.rm=TRUE), .groups="drop") %>% collect() %>%
      mutate(curve=curves[[cv]])
  })
  d <- bind_rows(per)
  tot <- max(d$FD)                                   # FD with all species selected
  d <- d %>% mutate(frac_species = n_species/max(n_species),
                    frac_FD = FD/tot,
                    panel = sprintf("%s, %s traits", tools::toTitleCase(tax), ts))
  acc <- bind_rows(acc, d)
}
acc$curve <- factor(acc$curve, levels=unname(curves))
pal <- c(pal_named("Max PD (time-scaled)", "Max PD (trait-scaled)", fd_lab = NULL, random_lab = "Random"),
         "Maximum FD" = "black")
lty <- c("Random"="dashed","Maximum FD"="solid",
         "Max PD (time-scaled)"="solid","Max PD (trait-scaled)"="solid")

p_a <- ggplot(acc, aes(frac_species, frac_FD, color=curve, linetype=curve))+
  geom_line(linewidth=0.8)+
  facet_wrap(~panel, nrow=1)+
  scale_color_manual(values=pal)+ scale_linetype_manual(values=lty)+
  labs(x="Fraction of species selected", y="Fraction of total functional diversity captured",
       color=NULL, linetype=NULL, tag="a")+
  theme_bw(base_size=11)+ theme(legend.position="bottom")

# ---- 3b: surrogacy scores (trait vs time), mean +/- sd, per taxon x trait-set ----
summ <- NULL
for(i in seq_len(nrow(sets))){
  s <- readRDS(file.path("surrogacy", sets$taxon[i], sets$traitset[i], "surrogacy_output.RDS"))$summary
  summ <- bind_rows(summ, data.frame(
    panel=sprintf("%s, %s", tools::toTitleCase(sets$taxon[i]), sets$traitset[i]),
    trait_mean=s$mean_surrogacy_trait, trait_sd=s$sd_surrogacy_trait,
    time_mean=s$mean_surrogacy_time,  time_sd=s$sd_surrogacy_time))
}
sl <- summ %>%
  pivot_longer(-panel, names_to=c("tree",".value"), names_sep="_") %>%
  mutate(tree=recode(tree, trait="Trait-scaled", time="Time-scaled"))
sl$panel <- factor(sl$panel, levels=rev(sort(unique(sl$panel))))

p_b <- ggplot(sl, aes(mean, panel, color=tree))+
  geom_vline(xintercept=c(0,1), linetype="dotted", colour="grey60")+
  geom_errorbarh(aes(xmin=pmax(mean-sd,-0.6), xmax=pmin(mean+sd,1.05)), height=0.18,
                 position=position_dodge(width=0.5))+
  geom_point(size=2.6, position=position_dodge(width=0.5))+
  scale_color_manual(values=pal_named("Time-scaled","Trait-scaled", fd_lab=NULL))+
  labs(x="Surrogacy for functional diversity\n(1 = as good as maximizing FD directly, 0 = random)",
       y=NULL, color=NULL, tag="b")+
  theme_bw(base_size=11)+ theme(legend.position="bottom")

fig3 <- p_a / p_b + plot_layout(heights=c(1, 0.85))
ggsave("figures/Fig3_surrogacy.png", fig3, width=11, height=7.2, dpi=150)
ggsave("figures/Fig3_surrogacy.pdf", fig3, width=11, height=7.2)
cat("wrote figures/Fig3_surrogacy.png / .pdf\n")

# Build Fig 5 in two trait-set variants (shared vs unique) with identical styling, to compare.
#   unique  -> from committed 100-rep means (tables/mean_*_novelty.csv)
#   shared  -> computed fresh from the shared trait-scaled trees (full species set, few reps)
suppressMessages({library(ape); library(caper); library(funrar); library(dplyr); library(tidyr);
                  library(tibble); library(readr); library(tools); library(ggplot2); library(patchwork)})
source("R/palette.R")

# ---- per-species ED / FU for a taxon x trait set (full species set, no occurrence filter) ----
compute_edfu <- function(taxon, traitset, nrep){
  short <- ifelse(taxon=="mammals","mammal","bird")
  time_mp <- readRDS(sprintf("phylogenies/%s_trees.rds", short))
  tf <- list.files(sprintf("phylogenies/output/%s_traits/%s/", traitset, taxon), full.names=TRUE); tf <- tf[endsWith(tf,".tre")]
  qf <- list.files(sprintf("trait_data/output/%s_traits/%s/", traitset, taxon), full.names=TRUE);  qf <- qf[endsWith(qf,".rds")]
  tn <- parse_number(file_path_sans_ext(basename(tf))); qn <- parse_number(file_path_sans_ext(basename(qf)))
  acc <- NULL
  for(n in 1:nrep){
    ti <- which(tn==n); tj <- which(qn==n); if(!length(ti)||!length(tj)) next
    phy <- read.tree(tf[ti]); tphy <- time_mp[[n]]; tr <- readRDS(qf[tj])
    common <- Reduce(intersect, list(phy$tip.label, tphy$tip.label, rownames(tr)))
    phy <- keep.tip(phy, common); tphy <- keep.tip(tphy, common); tr <- tr[common,,drop=FALSE]
    edt <- caper::ed.calc(phy,  polytomy.cf="none")$spp
    edm <- caper::ed.calc(tphy, polytomy.cf="none")$spp
    d <- compute_dist_matrix(tr, metric="euclidean", center=FALSE, scale=FALSE)
    fu <- uniqueness_tidy(com_df=data.frame(species=common, community=1), sp_col="species", dist_matrix=d)
    acc <- bind_rows(acc, data.frame(species=common,
        ed_trait=edt$ED[match(common,edt$species)], ed_time=edm$ED[match(common,edm$species)],
        fu=fu$Ui[match(common,fu$species)]))
    cat(format(Sys.time(),"%H:%M:%S"), taxon, traitset, "rep", n, "\n"); flush.console()
  }
  acc %>% group_by(species) %>% summarise(ed_trait=mean(ed_trait), ed_time=mean(ed_time),
                                          fu=mean(fu), .groups="drop") %>% mutate(taxon=tools::toTitleCase(taxon))
}

# ---- the two-panel Fig 5 from a data frame (taxon, ed_trait, ed_time, fu) ----
plot_fig5 <- function(d, out, subtitle){
  d$taxon <- factor(d$taxon, levels=c("Mammals","Birds"))
  ann_a <- d %>% group_by(taxon) %>% summarise(lab=sprintf("r = %.2f", cor(ed_trait,ed_time,use="complete.obs")),
                                               y=max(ed_trait,na.rm=TRUE), .groups="drop")
  p_a <- ggplot(d, aes(ed_time, ed_trait))+
    geom_point(alpha=0.12, size=0.5, colour="#1f78b4")+ geom_smooth(method="lm", se=FALSE, colour="black", linewidth=0.6)+
    geom_text(data=ann_a, aes(x=-Inf,y=y,label=lab), hjust=-0.15, vjust=1, size=3.6)+
    facet_wrap(~taxon, scales="free")+
    labs(x="Time-scaled evolutionary distinctiveness", y="Trait-scaled evolutionary\ndistinctiveness", tag="a")+
    theme_bw(base_size=11)
  dl <- d %>% pivot_longer(c(ed_trait,ed_time), names_to="tree", values_to="ed") %>%
    mutate(tree=recode(tree, ed_trait="Trait-scaled", ed_time="Time-scaled")) %>%
    group_by(taxon,tree) %>% mutate(ed_z=as.numeric(scale(ed))) %>% ungroup()
  ann_b <- dl %>% group_by(taxon,tree) %>%
    summarise(lab=sprintf("%s: r = %.2f", tree[1], cor(ed,fu,use="complete.obs")), .groups="drop") %>%
    group_by(taxon) %>% mutate(y=max(dl$fu,na.rm=TRUE)*c(1,0.9)[row_number()]) %>% ungroup()
  p_b <- ggplot(dl, aes(ed_z, fu, colour=tree))+
    geom_point(alpha=0.08, size=0.4)+ geom_smooth(method="lm", se=FALSE, linewidth=0.8)+
    geom_text(data=ann_b, aes(x=-Inf,y=y,label=lab), hjust=-0.05, size=3.4, show.legend=FALSE)+
    facet_wrap(~taxon, scales="free_y")+
    scale_colour_manual(values=pal_named("Time-scaled","Trait-scaled", fd_lab=NULL))+
    labs(x="Evolutionary distinctiveness (standardized)", y="Functional uniqueness", colour=NULL, tag="b")+
    theme_bw(base_size=11)+ theme(legend.position="bottom")
  fig <- p_a / p_b + plot_layout(heights=c(1,1.1)) + plot_annotation(subtitle=subtitle)
  ggsave(out, fig, width=9, height=7.6, dpi=150)
  cat("wrote", out, "\n")
}

# UNIQUE: committed means
un <- bind_rows(
  read.csv("tables/mean_mammal_novelty.csv") %>% transmute(taxon="Mammals", species, ed_trait=ed_trait_mean, ed_time=ed_time_mean, fu=fu_mean),
  read.csv("tables/mean_bird_novelty.csv")   %>% transmute(taxon="Birds",   species, ed_trait=ed_trait_mean, ed_time=ed_time_mean, fu=fu_mean))
plot_fig5(un, "figures/Fig5_unique.png", "Unique (taxon-specific) traits")

# SHARED: computed fresh
nrep <- 5
sh <- bind_rows(compute_edfu("mammals","shared",nrep), compute_edfu("birds","shared",nrep))
write.csv(sh, "tables/shared_edfu_fig5.csv", row.names=FALSE)
plot_fig5(sh, "figures/Fig5_shared.png", "Shared traits (body mass, litter/clutch size)")
cat("DONE both Fig5 variants\n")

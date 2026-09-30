# Compute per-species evolutionary distinctiveness (trait- and time-scaled) and functional
# uniqueness on the FULL tree (all tips, imputed traits, NO occurrence/spatial filter), for
# both trait sets (unique, shared) and both taxa. Non-spatial comparison => use every species.
#
# Writes tables/full_edfu.csv  (cols: trait_set, taxon, species, ed_trait, ed_time, fu)
#
# nrep trait-scaled trees per taxon capture imputation uncertainty; per-species values are
# averaged across reps. Correlations are over thousands of species and stable at modest nrep.
suppressMessages({library(ape); library(caper); library(funrar); library(dplyr); library(tools); library(readr)})

nrep <- 20

compute_edfu <- function(taxon, traitset, nrep){
  short   <- ifelse(taxon=="mammals","mammal","bird")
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
    d  <- compute_dist_matrix(tr, metric="euclidean", center=FALSE, scale=FALSE)
    fu <- uniqueness_tidy(com_df=data.frame(species=common, community=1), sp_col="species", dist_matrix=d)
    acc <- bind_rows(acc, data.frame(species=common,
        ed_trait=edt$ED[match(common,edt$species)], ed_time=edm$ED[match(common,edm$species)],
        fu=fu$Ui[match(common,fu$species)]))
    cat(format(Sys.time(),"%H:%M:%S"), taxon, traitset, "rep", n, "n=", length(common), "\n"); flush.console()
  }
  acc %>% group_by(species) %>% summarise(ed_trait=mean(ed_trait), ed_time=mean(ed_time), fu=mean(fu), .groups="drop") %>%
    mutate(taxon=tools::toTitleCase(taxon), trait_set=traitset)
}

# Optional args: Rscript R/compute_full_edfu.R <mammals|birds> <unique|shared>  recomputes only that
# combination and replaces its rows in the existing tables/full_edfu.csv (the rest are kept).
args <- commandArgs(trailingOnly=TRUE)
if(length(args) >= 2){
  new <- compute_edfu(args[1], args[2], nrep)
  old <- read.csv("tables/full_edfu.csv", stringsAsFactors=FALSE)
  old <- old[!(old$taxon == tools::toTitleCase(args[1]) & old$trait_set == args[2]), ]
  out <- bind_rows(old, new)
  cat("replaced rows for", args[1], args[2], "; other rows kept\n")
} else {
out <- bind_rows(
  compute_edfu("mammals","unique", nrep),
  compute_edfu("birds",  "unique", nrep),
  compute_edfu("mammals","shared", nrep),
  compute_edfu("birds",  "shared", nrep))
}
write.csv(out, "tables/full_edfu.csv", row.names=FALSE)
cat("wrote tables/full_edfu.csv rows:", nrow(out), "\n")
print(out %>% group_by(trait_set, taxon) %>% summarise(n=n(),
  r_ED=round(cor(ed_trait,ed_time),3), r_FU_trait=round(cor(fu,ed_trait),3), r_FU_time=round(cor(fu,ed_time),3), .groups="drop") %>% as.data.frame())
cat("DONE compute_full_edfu\n")

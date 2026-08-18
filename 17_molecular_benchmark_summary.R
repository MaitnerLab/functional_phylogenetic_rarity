# Molecular-phylogeny benchmark (Supplementary Table S10). Reproducible version of the analysis
# sketched in 09_comparisons_with_molecular_phylogenies.R: compares evolutionary distinctiveness on
# a TIME-scaled, a MOLECULAR, and TRAIT-scaled (shared and unique) mammal phylogeny, and asks which
# best predicts functional uniqueness. Species are restricted to those in the molecular tree, and
# functional uniqueness is computed from OBSERVED (non-imputed) traits, so any trait-scaling
# advantage cannot come from imputation. Saves a tidy correlation summary to
# tables/molecular_benchmark_summary.csv and the raw per-species table to novelty_data/output/.

library(ape); library(caper); library(funrar); library(dplyr); library(tidyr); library(tibble); library(readr)

n_reps <- 20   # replicate trait/tree reconstructions to pool over (full analysis: 100)

# Source: Upham, Esselstyn & Jetz (2019, PLOS Biology) DNA-only mammal phylogeny (VertLife), 4099
# species with genetic data, branch lengths in molecular substitutions (non-ultrametric). Same study
# as the completed/node-dated trees (5911 sp) used for the time-scaled analysis (via rtrees backbone).
mol <- read.tree("phylogenies/mammal_molecular_tree.newick")
mol$tip.label <- vapply(strsplit(mol$tip.label, "_"),
                        function(x) paste(x[1:2], collapse = "_"), character(1))
time_all <- readRDS("phylogenies/mammal_trees.rds")

sh_tree_dir <- "phylogenies/output/shared_traits/mammals/"
un_tree_dir <- "phylogenies/output/unique_traits/mammals/"
sh_trait_dir <- "trait_data/output/shared_traits/mammals/"
un_trait_dir <- "trait_data/output/unique_traits/mammals/"
sh_tree <- sort(list.files(sh_tree_dir, full.names = TRUE))
un_tree <- sort(list.files(un_tree_dir, full.names = TRUE))
sh_trait <- sort(list.files(sh_trait_dir, full.names = TRUE))
un_trait <- sort(list.files(un_trait_dir, full.names = TRUE))

edcol <- function(tr) { e <- caper::ed.calc(tr, polytomy.cf = "none")$spp; setNames(e$ED, e$species) }

rds_path <- "novelty_data/output/molecular_v_time_v_traits/mammal_novelty_comparisons.RDS"
if(file.exists(rds_path)){ out <- readRDS(rds_path) } else {
out <- NULL
for(i in seq_len(min(n_reps, length(sh_tree)))){
  message("molecular benchmark: replicate ", i)
  it <- readr::parse_number(tools::file_path_sans_ext(basename(sh_tree[i])))
  sh_tr <- read.tree(sh_tree[i]); un_tr <- read.tree(un_tree[i]); tt <- time_all[[it]]
  keep <- Reduce(intersect, list(mol$tip.label, tt$tip.label, sh_tr$tip.label, un_tr$tip.label))
  molK <- keep.tip(mol, keep); ttK <- keep.tip(tt, keep)
  shK <- keep.tip(sh_tr, keep); unK <- keep.tip(un_tr, keep)
  sh_tab <- readRDS(sh_trait[i])[keep, , drop = FALSE]
  un_tab <- readRDS(un_trait[i])[keep, , drop = FALSE]

  ed_time <- edcol(ttK); ed_mol <- edcol(molK); ed_ts <- edcol(shK); ed_tu <- edcol(unK)
  du <- funrar::compute_dist_matrix(un_tab, metric = "euclidean", center = FALSE, scale = FALSE)
  ds <- funrar::compute_dist_matrix(sh_tab, metric = "euclidean", center = FALSE, scale = FALSE)
  fu_u <- funrar::uniqueness_tidy(du, com_df = data.frame(species = keep), sp_col = "species")
  fu_s <- funrar::uniqueness_tidy(ds, com_df = data.frame(species = keep), sp_col = "species")
  fu_u <- setNames(fu_u$Ui, fu_u$species); fu_s <- setNames(fu_s$Ui, fu_s$species)

  out <- bind_rows(out, data.frame(species = keep, rep = i,
    ed_time = ed_time[keep], ed_molecular = ed_mol[keep],
    ed_trait_shared = ed_ts[keep], ed_trait_unique = ed_tu[keep],
    fu_shared = fu_s[keep], fu_unique = fu_u[keep]))
}
dir.create("novelty_data/output/molecular_v_time_v_traits", recursive = TRUE, showWarnings = FALSE)
saveRDS(out, rds_path)
}

corr <- function(df) c(ed_time = cor(df$fu, df$ed_time), ed_molecular = cor(df$fu, df$ed_molecular),
                       ed_trait = cor(df$fu, df$ed_trait))
rows <- rbind(
  data.frame(trait_set = "shared", subset = "all species",
             t(corr(transform(out, fu = fu_shared, ed_trait = ed_trait_shared)))),
  data.frame(trait_set = "unique", subset = "all species",
             t(corr(transform(out, fu = fu_unique, ed_trait = ed_trait_unique)))))

# complete-case species (observed traits) require the raw Amniote database; add those rows if present
amn_path <- "trait_data/Amniote_trait_db/Data_Files/Amniote_Database_Aug_2015.csv"
if(file.exists(amn_path)){
  amn <- read.csv(amn_path, na.strings = "-999") %>%
    filter(class == "Mammalia") %>% mutate(sp = gsub(" ", "_", paste(genus, species)))
  shared_traits <- c("adult_body_mass_g","litter_or_clutch_size_n")
  unique_traits  <- c("adult_body_mass_g","adult_svl_cm","female_maturity_d","gestation_d",
                      "litter_or_clutch_size_n","litters_or_clutches_per_y","longevity_y","weaning_d")
  cs <- amn$sp[stats::complete.cases(amn[, shared_traits])]
  cu <- amn$sp[stats::complete.cases(amn[, unique_traits])]
  rows <- rbind(rows,
    data.frame(trait_set = "shared", subset = "complete cases",
               t(corr(transform(out[out$species %in% cs, ], fu = fu_shared, ed_trait = ed_trait_shared)))),
    data.frame(trait_set = "unique", subset = "complete cases",
               t(corr(transform(out[out$species %in% cu, ], fu = fu_unique, ed_trait = ed_trait_unique)))))
} else {
  message("Amniote database not found; complete-case rows omitted (all-species rows still written).")
}
rows <- rows[order(rows$trait_set, rows$subset), ]
write.csv(rows, "tables/molecular_benchmark_summary.csv", row.names = FALSE)
print(rows)

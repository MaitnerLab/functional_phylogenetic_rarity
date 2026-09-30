# Correct erroneous sub-year maximum longevities in the Amniote mammal trait table.
#
# The Amniote database (Myhrvold et al. 2015) records maximum longevity under one year for 108
# mammals, 105 of them as exact whole months: sub-annual ages (e.g. weaning age) misfiled as
# longevity. No mammal has a maximum longevity much below one year, and sub-annual values are
# impossible for the bats, carnivores, macropods, lagomorphs and gymnures among them. Because the
# trait is log-transformed before rescaling, a one-month value becomes a ~4 SD outlier that
# dominates trait-scaled distinctiveness for that species. See SI Methods, "Longevity
# corrections", and trait_data/longevity_corrections_README.md (sources and provenance).
#
# Rule (approved 2026-09-28), applied only to records with longevity_y < 1:
#   1. REPLACE: where an independent database holds a value, use it: AnAge (Tacutu et al. 2018,
#      Build 15) first, then PanTHERIA (Jones et al. 2009). One species, Eligmodontia typus, is
#      CONFIRMED at its Amniote value by PanTHERIA and is kept.
#   2. SET MISSING (to be imputed by the same phylogenetic model as every other missing trait):
#      if longevity < 0.5 y (impossible for any mammal), or if the species is not a small (< 100 g)
#      rodent or shrew, the only groups in which maximum longevities of 6 to 12 months are documented.
#   3. RETAIN: small rodents and shrews at 0.5 to 1 y with no independent record.
# COMBINE (Soria et al. 2021) was checked and rejected as a source: it coalesces Amniote and
# reproduces 88 of the 108 sub-year values unchanged.
#
# Step 2, RELATIVES RULE (approved 2026-09-29), applied to records of 1 y and more. The same
# misfiling also produces values above one year (e.g. Hystrix crassispinis, a 4.6 kg porcupine, at
# 1.42 y = 17 months; Alcelaphus lichtensteinii at 2.9 y), but values of 1 to 5 y are usually
# correct (median AnAge/PanTHERIA-to-Amniote ratio 1.0 in every band), so neither a higher cutoff
# nor a body-mass rule separates the errors. Instead a record is flagged when it is more than
# `relatives_factor` (3) times below the SHORTEST independent maximum longevity recorded for any
# congener (confamilial if the genus has no independent record), unless the species' own
# independent value is within `confirm_factor` (1.5) of it. Validated on the 1,280 mammals with an
# independent value: zero false positives, 4 of the 6 known errors above 1 y caught. Flagged
# records are REPLACED by the species' own independent value where one exists, otherwise SET
# MISSING and imputed from those same relatives by the phylogenetic model.
#
# Every decision is written to a log so the correction is auditable and reproducible.
correct_longevity <- function(traits, amniote,
                              anage_file = "trait_data/AnAge/anage_data.txt",
                              pantheria_file = "trait_data/PanTHERIA/PanTHERIA_1-0_WR05_Aug2008.txt",
                              log_file = "tables/longevity_corrections_log.csv",
                              small_mass_g = 100, impossible_y = 0.5,
                              relatives_factor = 3, confirm_factor = 1.5){
  stopifnot(all(c("scientific_name", "longevity_y", "adult_body_mass_g") %in% names(traits)))
  lv   <- suppressWarnings(as.numeric(traits$longevity_y))
  flag <- !is.na(lv) & lv < 1
  if(!any(flag)){ message("correct_longevity: no sub-year longevities found; nothing to do"); return(traits) }

  # taxonomy from the full Amniote table (key = "Genus species", as in scientific_name)
  akey  <- paste(amniote$genus, amniote$species)
  am_i  <- match(traits$scientific_name, akey)
  ord   <- amniote$order[am_i]; gen <- amniote$genus[am_i]; fam <- amniote$family[am_i]
  mass  <- suppressWarnings(as.numeric(traits$adult_body_mass_g))
  small <- ord %in% c("Rodentia", "Soricomorpha") & (is.na(mass) | mass < small_mass_g)

  # independent values: AnAge (years) then PanTHERIA (months -> years; -999 = missing)
  an <- read.delim(anage_file, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  an <- an[an$Class == "Mammalia", ]
  an_val <- suppressWarnings(as.numeric(an[["Maximum longevity (yrs)"]]))
  anage  <- an_val[match(traits$scientific_name, paste(an$Genus, an$Species))]
  pa <- read.delim(pantheria_file, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
  pa_val <- suppressWarnings(as.numeric(pa[["17-1_MaxLongevity_m"]])); pa_val[pa_val < 0] <- NA
  panth  <- pa_val[match(traits$scientific_name, pa$MSW05_Binomial)] / 12
  indep  <- ifelse(!is.na(anage), anage, panth)
  source <- ifelse(!is.na(anage), "AnAge", ifelse(!is.na(panth), "PanTHERIA", NA))

  # shortest independent maximum longevity among relatives (genus, else family): one value per
  # reference species (the larger of AnAge and PanTHERIA, both being maxima), then the minimum
  # across the species of the genus/family (the validated form of the rule)
  refs <- rbind(data.frame(sp = paste(an$Genus, an$Species), genus = an$Genus, family = an$Family, y = an_val, stringsAsFactors = FALSE),
                data.frame(sp = pa$MSW05_Binomial, genus = pa$MSW05_Genus, family = pa$MSW05_Family, y = pa_val / 12, stringsAsFactors = FALSE))
  refs <- refs[!is.na(refs$y), ]; refs <- refs[order(refs$sp, -refs$y), ]; refs <- refs[!duplicated(refs$sp), ]
  gen_min <- tapply(refs$y, refs$genus, min); fam_min <- tapply(refs$y, refs$family, min)
  rel_min <- unname(gen_min[gen]); rel_level <- ifelse(!is.na(rel_min), "genus", NA)
  use_fam <- is.na(rel_min) & !is.na(fam_min[fam]); rel_min[use_fam] <- fam_min[fam[use_fam]]; rel_level[use_fam] <- "family"

  action <- rep(NA_character_, nrow(traits)); newv <- lv; rule <- rep(NA_character_, nrow(traits))
  i <- which(flag); rule[i] <- "sub_year"
  for(j in i){
    if(!is.na(indep[j])){
      action[j] <- if(isTRUE(all.equal(indep[j], lv[j], tolerance = 0.05))) "confirmed" else "replaced"
      newv[j]   <- indep[j]
    } else if(lv[j] < impossible_y || !small[j]){
      action[j] <- "set_missing"; newv[j] <- NA_real_
    } else {
      action[j] <- "retained"
    }
  }
  # step 2: relatives rule on records of 1 y and more
  confirmed <- !is.na(indep) & indep / lv < confirm_factor
  flag2 <- !is.na(lv) & lv >= 1 & !confirmed & !is.na(rel_min) & lv < rel_min / relatives_factor
  i2 <- which(flag2); rule[i2] <- "relatives"
  for(j in i2){
    if(!is.na(indep[j])){ action[j] <- "replaced"; newv[j] <- indep[j] }
    else { action[j] <- "set_missing"; newv[j] <- NA_real_ }
  }
  ii <- c(i, i2)
  log <- data.frame(scientific_name = traits$scientific_name[ii], order = ord[ii], family = fam[ii],
                    adult_body_mass_g = mass[ii], amniote_longevity_y = lv[ii], rule = rule[ii],
                    relatives_min_y = rel_min[ii], relatives_level = rel_level[ii],
                    action = action[ii], new_longevity_y = newv[ii], source = source[ii],
                    stringsAsFactors = FALSE)
  log <- log[order(log$rule, log$action, log$scientific_name), ]
  dir.create(dirname(log_file), showWarnings = FALSE, recursive = TRUE)
  write.csv(log, log_file, row.names = FALSE)

  for(r in c("sub_year", "relatives")){ tb <- table(log$action[log$rule == r])
    message(sprintf("correct_longevity [%s]: %d records: %s", r, sum(log$rule == r), paste(names(tb), tb, sep = " = ", collapse = ", "))) }
  message("correct_longevity: log written to ", log_file)
  traits$longevity_y <- newv
  traits
}

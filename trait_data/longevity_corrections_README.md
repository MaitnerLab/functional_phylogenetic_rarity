# Independent longevity sources used to correct Amniote maximum-longevity errors

Downloaded 2026-09-28 for the longevity correction step in 03_prep_traits.R (see SI Methods,
"Longevity corrections"). Amniote records 108 mammal maximum longevities under one year, 105 of
them exact whole months (sub-annual ages misfiled as longevity). These databases supply
independent values where they exist; COMBINE (Soria et al. 2021) was checked and rejected as a
source because it inherits Amniote's values verbatim.

Two rules are applied (R/correct_longevity.R; audit log tables/longevity_corrections_log.csv):
(1) sub-year values are replaced from AnAge/PanTHERIA, retained for small rodents and shrews at
0.5 to 1 y, and otherwise set missing; (2) added 2026-09-29 because the same misfiling produces
values above one year (e.g. a 4.6 kg porcupine at 17 months), any value of 1 y or more that is
more than threefold below the shortest independent maximum longevity among its congeners
(confamilials if the genus has none), and not confirmed by the species' own independent value,
is replaced from AnAge/PanTHERIA where possible and otherwise set missing. Rule 2 was validated on
the 1,280 mammals with an independent value (no false positives; 4 of 6 known errors above 1 y
caught). Set-missing values are imputed by the same phylogenetic model as every other gap.

- AnAge/anage_data.txt (Build 15): Human Ageing Genomic Resources, Tacutu et al. 2018,
  https://genomics.senescence.info/species/dataset.zip . release.html records the build.
- PanTHERIA/PanTHERIA_1-0_WR05_Aug2008.txt: Jones et al. 2009, Ecology 90:2648 (Ecological
  Archives E090-184), https://esapubs.org/archive/ecol/E090/184/ . Longevity is in months;
  -999 = missing.

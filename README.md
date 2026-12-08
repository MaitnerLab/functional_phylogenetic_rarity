# functional_phylogenetic_rarity

[![DOI](https://zenodo.org/badge/github/942813593.svg)](https://doi.org/10.5281/zenodo.24981204)

Analysis code for the manuscript **"Phylogenies capture functional diversity when branch lengths
measure phenotypic change"**.

- **Authors:** Brian S. Maitner, William D. Pearse, Patrick R. Roehrdanz, Cristian Román-Palacios,
  Cyrille Violle, Brian J. Enquist
- **Companion R package (`traittree`):** on CRAN at https://CRAN.R-project.org/package=traittree
  (source at https://github.com/bmaitner/traittree; release 0.1.0 archived at
  https://doi.org/10.5281/zenodo.24693544)
- **Code repository:** https://github.com/MaitnerLab/functional_phylogenetic_rarity
- **License:** MIT for the code (see [LICENSE](LICENSE)). Third-party images in
  `figures/candidates/photos/` carry their own licences (see the README in that folder).

---

## What the paper asks

Whether a phylogeny can stand in for traits that nobody measured has been argued since
phylogenetic diversity was proposed as a conservation currency. That debate has treated a
phylogeny as one thing. It is two: a **topology**, which records shared ancestry, and a set of
**branch lengths**, which say how much difference that ancestry implies. Almost every test has
measured branches in time.

This project keeps the topology fixed and replaces each branch length with the amount of
phenotypic change inferred along it. Ancestral states are reconstructed under a multivariate
Brownian-motion model (`Rphylopars`, which handles correlated and partly missing traits), and each
branch becomes the Euclidean distance in standardized trait space between the reconstructed values
at its two ends. Because the two trees share a topology, any difference in performance between
them belongs to the branch lengths alone.

### Four descriptions of how different species are

| Description | What it uses |
|---|---|
| **Measured traits** | Distances in the functional space of the traits in hand. |
| **Time-scaled (dated) phylogeny** | The original branch lengths, in units of time. |
| **Blended distances** | Trait and phylogenetic distance matrices mixed with a weight (Cadotte et al. 2013). |
| **Trait-scaled phylogeny** | Branch lengths rescaled to inferred phenotypic change (`traittree::scale_branches_multidimensional`). |

### Two objectives

- **Accumulation.** How much functional diversity a growing set of species or grid cells captures
  under greedy selection. Scored as surrogacy: the area under the accumulation curve relative to
  random selection (0) and direct maximization (1), following Mazel et al. (2018).
- **Ranking.** How well a description orders individual species by distinctiveness. Scored as the
  correlation with nearest-neighbour functional uniqueness.

### Main results

1. **Simulations.** With traits partly measured and evolutionary rates varying among lineages, the
   trait-scaled tree is the best of the parameter-free descriptions. A dated tree is preferred in
   under three percent of scenarios, and in none at the rate variation estimated for real birds
   and mammals. The advantage extends to traits held out of the rescaling.
2. **Rescale to accumulate, blend to rank.** Rescaling is the better way to combine traits and
   phylogeny when diversity is accumulated; blending is better when individual species are ranked.
3. **Real birds and mammals.** Rescaling raises phylogenetic surrogacy for functional diversity,
   including on the data and code of Mazel et al. (2018). A tree rescaled with one or two traits
   describes functional distinctiveness better than those traits do.
4. **Conservation.** Which species would be prioritized changes substantially between the two
   trees. Which places changes much less, because area-level phylogenetic prioritization largely
   tracks species richness.

### Terms used throughout the code

| Term | Meaning |
|---|---|
| **Time-scaled** / `_time` | Computed on the dated phylogeny. |
| **Trait-scaled** / `_trait` | Computed on the rescaled phylogeny. |
| **Shared traits** | Adult body mass and litter or clutch size, available for both classes. |
| **Unique traits** | Taxon-specific sets: eight mammal life-history traits (Amniote database), seven bird morphological traits (AVONET). |
| **PD / PDI** | Faith's phylogenetic diversity and its richness-standardized index, per grid cell. |
| **FRic, occupied bins, dendrogram FD** | The three functional-diversity metrics: convex-hull volume, occupied cells of a gridded trait space, and total branch length of a UPGMA trait dendrogram. |
| **ED** | Evolutionary distinctiveness (fair proportion), per species. |
| **FU** | Functional uniqueness: trait distance to the nearest neighbour (`funrar`). |
| **Feature diversity** | The full set of heritable differences among species, measured or not (Faith 1992). In simulations this is the complete trait pool. |

---

## Repository structure

```
functional_phylogenetic_rarity/
├── 01_ to 06_                      # Data preparation, trait-scaled trees, per-cell diversity
├── 09_, 17_                        # Molecular-phylogeny benchmark
├── 10_ to 13_                      # Species-level and area-level surrogacy
├── 14_, 15_                        # Latitudinal gradient (Supplementary Discussion 1)
├── 16_                             # Metric-sensitivity checks
├── 18_ to 18q_                     # Simulation suite
├── 19_, 20_                        # Supplementary tables; package versions and citations
├── 21_                             # Trait-coverage (leave-k-out) experiment on real data
├── 22_ to 30_                      # Blending versus rescaling; Mazel et al. replication; sensitivity
├── R/                              # Helper functions and figure builders
├── superseded/                     # Retired scripts, kept for provenance only
├── external/FD_PD_Max              # Git submodule: code released with Mazel et al. (2018), used by 31_mazel_replication.R
├── phylogenies/                    # Time-scaled and trait-scaled trees
├── trait_data/                     # Imputed, standardized trait tables (raw databases not tracked)
├── spatial_data/                   # Grid template (range data not tracked)
├── surrogacy*/                     # Cached accumulation curves and per-replicate results
├── simulation_outputs/             # Cached output of earlier simulation experiments
├── figures/                        # Figures; candidates/ holds drafts and the species photographs
├── tables/                         # Result tables (.csv), supplementary tables, package .bib
├── renv.lock                       # Exact package versions
├── simulation_theory.md            # Notes on the simulation design
├── notes.md                        # Open to-do items
└── README.md
```

> **What is and is not tracked.** Raw inputs are not committed (see [.gitignore](.gitignore)):
> the IUCN and BirdLife range maps and everything derived from them at species level
> (`spatial_data/{mammals,birds}`), the raw trait databases, the downloaded bird trees, the
> protected-area polygons, and heavy intermediates (`spatial_data/output/`, `novelty_data/`).
> The IUCN and BirdLife terms of use do not permit redistribution, so range data must be obtained
> from the providers. Committed results (`tables/`, `figures/`, `surrogacy*/`, the trait-scaled
> trees and imputed trait tables) let you inspect and replot results without a full re-run.

---

## Where each manuscript item comes from

Several files keep the figure number they had in an earlier draft. The table gives the current
numbering.

### Main text

| Item | Built by | Reads |
|---|---|---|
| **Fig. 1** Four ways to describe difference | `R/build_fig1_three_tools.R` | (schematic) |
| **Fig. 2** How a trait-scaled tree is built | `R/build_fig_method_flow.R` | (schematic) |
| **Fig. 3** Preferred description across rate variation and trait coverage | `R/build_fig_sim_phase_continuous.R adapt` | `18c`, `18d`, `18e`; `R/compute_real_rate_cv.R` for the real-taxon lines |
| **Fig. 4** Preference depends on the objective | `R/build_fig_objectives.R` | `18m` (`tables/sim_three_way_random_metriccv2.csv`) |
| **Fig. 5** Surrogacy on real birds and mammals | `R/build_fig3_surrogacy.R` | `10`, `10b` |
| **Fig. 6** Species and places | `R/build_fig_edshare_maps.R` (a, b); `R/build_fig_species_shift.R composite` (c, d and assembly) | `tables/full_edfu.csv`; photographs via `R/fetch_species_photos.R` then `R/apply_photo_overrides.R` |
| **Fig. 7** Distinctiveness against functional uniqueness | `R/build_fig5_final.R` | `tables/full_edfu.csv` |
| **Table 1** Ten most distinct species per class | `R/build_table1_species_maps.R` | `tables/full_edfu.csv` |
| Shares quoted in the text ("preferred in X percent of scenarios") | `R/estimate_phase_shares.R` | uniform designs from `18m` |

### Supplementary figures

| Item | Driver | Builder |
|---|---|---|
| S1 Trait-evolution models | `18f` | `R/build_fig_sim_phase_models.R` |
| S2 Rate correlation among traits | `18h` | `R/build_fig_sim_phase_ratecorr.R` |
| S3 Number of traits | `18i` | `R/build_fig_sim_phase_ntraits.R` |
| S4 Tree-generating model | `18j` | `R/build_fig_sim_phase_treegen.R` |
| S5 Dimensionality reduction | `18l` | `R/build_fig_sim_phase_pca.R` |
| S6 Phylogenetic resolution | `18o` | `R/build_fig_sim_phase_resolution.R` |
| S7 Square-root-transformed dated tree | `18m` | `R/build_fig_sim_phase_sqrt.R` |
| S8 Area-level simulation | `18g` | `R/build_fig_sim_phase_area.R` |
| S9 Convergence of PD and FD with trait number | `18k` | `R/build_fig_tucker_pdfd.R` |
| S10 Trait-coverage experiment | `21` | `R/build_fig_leave_k_out.R` |
| S11 Convex-hull saturation | | `R/build_fig_saturation.R` |
| S12 Area-level accumulation curves | `11` | `R/build_fig_area_curves.R` |
| S13 Global maps of PD and PDI | `05`, `06` | `R/build_fig4_maps.R` |
| S14 Single-trait latitudinal gradients | `15` | `R/build_fig_single_trait_gradient.R` |
| S15, S16 Distinctiveness reshuffle; shared-trait version | `R/compute_full_edfu.R` | `R/build_fig5_final.R` |
| S17 Area-level surrogacy, both trait sets | `11`, `12`, `13` | `R/build_fig_si_area_summary.R` |
| S18 Area-level surrogacy summary | `11`, `12`, `13` | `R/build_fig_area_summary.R` |
| S19 Latitudinal shift in PD | `14` | `R/build_fig4_combined.R` |
| S20 Point predictions against posterior draws | `32_posterior_draw_sensitivity.R` | `R/build_fig_posterior_draws.R` |
| S21 Priority cells on the two trees | | `R/build_fig_places_maps.R` |
| S22 Held-out traits | `18p` | `R/build_fig_sim_phase_continuous.R heldout` |
| S23 Held-out traits across rate correlations | `18q` | `R/build_fig_sim_phase_ratecorr.R heldout` |

### Supplementary tables

| Item | Written by |
|---|---|
| S1 to S11 | `19_build_si_tables.R`, from the result tables of scripts 10 to 18 (`tables/si_tables/`) |
| S12 Blending against rescaling, by trait coverage | `30_blend_cv_by_coverage.R` |
| S13 Blend exponent and cross-validated weight | `27_blend_pnorm_cvtarget.R`, `28_blend_pnorm_identifiability.R` |
| S14 Blending against rescaling for selecting areas | `26_area_blend_real.R` |
| S15 The 100 most distinct species per class | `R/build_table1_species_maps.R` |
| S16 Replication on the data of Mazel et al. (2018) | `31_mazel_replication.R` |
| S17 Held-out traits in the trait-coverage experiment | `21_leave_k_out_surrogacy.R` |
| S18 Sources and licences of the images in Fig. 6 | `R/build_fig_species_shift.R composite` |

---

## Analysis pipeline

Numbered scripts at the repository root source helpers from `R/`. Birds and mammals are both
processed, for the shared and the unique trait sets. The numbers group related scripts and
roughly follow the order in which the analyses were written, which is not always the order in
which they must be run. The run order is given first, then what each script does.

### Run order

Script numbers alone do not give a working run order, for three reasons: some steps live in `R/`
and have no number, script 19 collects results from scripts numbered above it, and two scripts
need inputs from outside the repository. The stages below are in dependency order. Within a stage, scripts separated by commas
are independent of each other, and an arrow (`→`) means the left script must finish first. Run
every command from the project root.

| Stage | Run | Needs |
|---|---|---|
| 1. Inputs | Place the raw data (see [Data sources](#data-sources)); `git submodule update --init` | |
| 2. Preparation | `01` → `02` → `03` | Raw range maps and trait databases. `02` builds the mammal trees for the species that `01` mapped. |
| 3. Trees | `04` → `04c` | Stage 2. `04c` must run before anything below that uses birds. |
| 4. Species-level tables | `R/compute_full_edfu.R`, `R/compute_real_rate_cv.R` | Stage 3 |
| 5. Per-cell metrics | `05` → `06`, `14`; `15`, `R/compute_baseline_gradient_byrep.R` | Stages 2 and 3 |
| 6. Surrogacy | `10` → `10b`; `R/download_wdpa.R` → `11`; `12`, `13`, `16`, `26` | Stages 2 and 3 |
| 7. Molecular benchmark | `17` | Stage 3 and the Amniote database. `09` is the exploratory version of the same analysis, and Supplementary Table S10 comes from `17`. |
| 8. Trait coverage and blending | `21`, `22`, `23`, `24`, `25`, `27`, `28`, `30` | Stage 3. `29` is a simulation and needs no data. |
| 9. Simulations | `18c` → `18d` → `18e`; `18m`; all other `18*` in any order | Nothing |
| 10. Replication and sensitivity | `31`, `32` | External inputs, see below |
| 11. Tables | `19`, `R/estimate_phase_shares.R`, `R/build_table1_species_maps.R` | Stages 4 to 9 |
| 12. Figures | Builders listed under [Where each manuscript item comes from](#where-each-manuscript-item-comes-from) | The stage that feeds each figure |
| 13. Citations | `20` | |

Points where the numbering would mislead:

- **`04b` is not part of a clean run.** It re-ran the mammal unique-trait trees after the
  longevity correction was added to script 03. Starting from scratch, script 04 already uses the
  corrected traits, and `04b` finds every tree present and does nothing.
- **`04d` is not part of a clean run either.** Three tree sets (bird unique, bird shared, mammal
  shared) had been fitted on log10 traits that were not standardized, because of a typo in
  `R/rescale_multiphylo.R` that was fixed after those trees existed. `04d` refitted them on
  standardized traits in December 2026 (old outputs are kept in folders ending `_unstandardized`
  and in `archive_unstandardized/`). Starting from scratch, script 04 already standardizes
  (and script 03 writes one row per bird species), so `04d` does nothing.
- **`04c` changes the bird inputs in place.** It restricts `phylogenies/bird_trees.rds`, the
  trait-scaled bird trees and the imputed bird trait tables to the 10,048 mapped species. Every
  bird result in the paper was computed after it. `10b` refuses to run on the unpruned tree; the
  other scripts do not check.
- **`10` and `10b` are run as a pair.** Script 10 computes all four taxon by trait-set
  combinations and saves the two mammal results. `10b` computes (or, if script 10 already did so
  on the pruned trees, reloads) the two bird results, saves them, and writes
  `tables/species_level_surrogacy_summary.csv` from all four. The second half of script 10
  (occupied-bin and coverage metrics at the species level) is exploratory and feeds no figure or
  table.
- **`18c`, `18d` and `18e` build one table in sequence.** `18c` writes the broad sample
  (`tables/sim_three_way_random_logn.csv`), `18d` copies it and adds points along the boundaries
  (`..._adapt.csv`), and `18e` appends high-rate-variation points to that same file. Fig. 3 reads
  the result. Run each with its default arguments.
- **`18m` writes three tables in one run.** The designs are defined at the top of the script
  and run one after another: `sqrt` (Supplementary Fig. S7), `unif` (the shares quoted for the
  descriptions of Fig. 3, via `Rscript R/estimate_phase_shares.R unif`) and `metriccv2` (Fig. 4
  and the shares that include blends). No arguments are needed, and the three runs together take
  about an hour and a half on 8 cores. An optional output directory
  re-runs everything from scratch without touching the committed tables, which is how to check
  that they reproduce: `Rscript 18m_sim_three_way_sqrt.R 3 some/other/dir`.
- **`19` runs late despite its number.** It assembles Supplementary Tables S1 to S11 from the
  result tables of scripts 10b, 11, 12, 13, 14, 16, 17, 18e and 18f, and warns about any that are
  missing.
- **`31` needs trees that are not in the repository**: the Mazel et al. code and data in the
  `external/FD_PD_Max` submodule, the Faurby and Svenning (2015) mammal trees at
  `phylogenies/external/faurby_svenning_2015_mammals.nex`, and the Jetz et al. (2012) bird trees
  at `phylogenies/external/jetz*.tre` (or `.nex`).
- **`32` needs the source of `traittree`, not only the installed package.** Clone
  https://github.com/bmaitner/traittree (release 0.1.0 or later) next to this repository, so
  that it sits at `../traittree`.
- **Figure builders with an internal order.** `R/build_fig_places_maps.R` runs before
  `R/build_fig_edshare_maps.R`, and `R/build_species_shift_data.R`, `R/fetch_species_photos.R`
  and `R/apply_photo_overrides.R` run, in that order, before `R/build_fig_species_shift.R`.

The time-scaled trees, the trait-scaled trees and the imputed trait tables are committed, so
stages 4, 8 and 10 and the species-level half of stage 6 (`10`, `10b`) can be run from a clone
without the range maps. Stage 7 additionally needs the Amniote database, which is not committed.
Stage 9 needs no data at all. Stages 2 and 5, and the area-level scripts of stage 6, need the
range maps.

### Data and trees

| Script | Purpose |
|---|---|
| **01_prep_spatial_data.R** | Rasterize IUCN (mammal) and BirdLife (bird) range maps onto a 100 km equal-area grid and write tidy species-by-cell Parquet. Keeps extant, resident, breeding and non-breeding range; drops marine mammals and seabirds. Reconciles BirdLife and McTavish bird taxonomy via `clootl`. |
| **02_prep_phylogenies.R** | Time-scaled trees: 100 mammal synthesis trees via `rtrees`, 100 bird trees sampled from the McTavish et al. phylogeny via `clootl`. |
| **03_prep_traits.R** | Assemble and clean trait tables; define the shared and unique trait sets; drop poorly covered or strongly correlated traits; log-transform skewed traits. Applies `R/correct_longevity.R` to erroneous mammal longevities. |
| **04_prep_trait_scaled_phylogenies.R** | Rescale every time-scaled tree with `R/rescale_multiphylo.R` (wrapping `traittree`). Writes trees to `phylogenies/output/` and imputed, standardized traits to `trait_data/output/`. |
| **04b_rerun_mammal_unique_trees.R** | Re-run of the mammal unique-trait rescaling after the longevity correction (resumable). Not needed in a run from scratch. |
| **04d_rebuild_standardized_trees.R** | Refit of the bird unique, bird shared and mammal shared trait-scaled trees on standardized traits (resumable, index range). Not needed in a run from scratch. |
| **04c_prune_birds_to_mapped.R** | Restrict every bird tree and trait table to the 10,048 species with range maps, so species-level and area-level bird analyses use the same species. Branch lengths are pruned, not refitted. |
| **05_make_diversity_metric_rasters.R** | Per grid cell: PD and PDI on both trees and FRic, across replicate trees. |
| **06_analyze_spatial_data.R** | Average the per-cell metrics across replicates; correlations among richness, PD and FD; difference and hotspot maps. |

### Species-level results

| Script | Purpose |
|---|---|
| **R/compute_full_edfu.R** | Evolutionary distinctiveness on both trees and functional uniqueness for every species, averaged over 20 replicate trees. Writes `tables/full_edfu.csv`, the source of Fig. 7, Table 1 and the species panels of Fig. 6. Run with `Rscript R/compute_full_edfu.R`. |
| **09_comparisons_with_molecular_phylogenies.R**, **17_molecular_benchmark_summary.R** | Benchmark time-scaled, molecular (Upham et al. 2019, DNA-only) and trait-scaled trees as guides to functional uniqueness, on overlapping species only (Supplementary Table S10). |
| **21_leave_k_out_surrogacy.R** | Trait-coverage experiment: every non-empty subset of the measured traits is used to rescale the tree, and each description is scored against uniqueness on the full trait set and on the held-out traits only. |
| **32_posterior_draw_sensitivity.R** | Sensitivity of trait-scaled branch lengths to how species without trait records are handled. |

### Surrogacy (accumulation objective)

| Script | Purpose |
|---|---|
| **10_species_level_surrogacy.R**, **10b_species_level_surrogacy_birds.R** | Species-level surrogacy following Mazel et al. (2018): accumulation curves for random selection, maximum FD, and maximum PD on each tree. `10b` is the bird half re-run on the pruned trees. |
| **11_area_level_surrogacy.R** | Area-level surrogacy for convex-hull and occupied-bin richness: grid cells selected by greedy complementarity, with a protected-area coverage baseline. |
| **12_area_endemism_surrogacy.R** | The same for functional endemism (`R/spatial_endemism.R`). |
| **13_area_dendro_fd_surrogacy.R** | The same for dendrogram functional diversity, with a species-richness baseline ordering. |
| **16_si_sensitivity_analyses.R** | Sensitivity to occupied-bin resolution and to dendrogram clustering method. |
| **31_mazel_replication.R** | Re-run of Mazel et al. (2018) on their data and code, changing only the branch lengths. |

### Latitudinal gradient (Supplementary Discussion 1)

| Script | Purpose |
|---|---|
| **14_latitude_gradient.R** | Per-cell PD and PDI against distance from the equator on both trees; slope table. |
| **15_single_trait_gradient.R** | The same, rescaling by each trait individually. |

### Simulations (`18*`)

Each simulated assemblage is a 200-tip tree on which a pool of traits evolves with rate variation
among branches. A fraction of the traits is treated as measured, every description is built from
that fraction, and each is scored against the complete pool. Engines are
`R/simulate_incomplete_traits.R` and `R/simulate_three_way.R`. All drivers are deterministic and
resumable, checkpointing to `tables/sim_three_way_*.csv`.

| Script | Purpose |
|---|---|
| **18c, 18d, 18e** | Broad, boundary-refining and high-rate-variation sampling of the rate-variation by trait-coverage plane (Fig. 3). |
| **18m** | Adds a square-root-transformed dated tree and the blend arms; also runs the designs that sample the plane uniformly, from which every quoted share is taken. |
| **18n** | Whether the dependence on objective holds across models of trait evolution. |
| **18f, 18h, 18i, 18j, 18l, 18o** | Robustness to the trait-evolution model, rate correlation among traits, number of traits, tree-generating model, dimensionality reduction, and phylogenetic resolution. |
| **18g** | Area-level version with simulated ranges (Rangel et al. 2007). |
| **18k** | Convergence of phylogenetic and functional diversity as the number of traits grows. |
| **18p, 18q** | Every description scored against the unmeasured traits only, under the main model and across rate correlations. |
| **18, 18b** | The earlier grid and three-way prototype the suite grew out of. |

### Blending against rescaling

| Script | Purpose |
|---|---|
| **22_distance_blend_comparison.R**, **23_blend_tree_comparison.R** | Head-to-head of blended distances and the rescaled tree on real data. |
| **24_blend_component_comparison.R**, **29_blend_component_sim.R** | Which tree belongs inside a blend, on real data and in simulation. |
| **25_blend_cv_tuning.R**, **30_blend_cv_by_coverage.R** | Choosing the mixing weight by cross-validation within the measured traits. |
| **27_blend_pnorm_cvtarget.R**, **28_blend_pnorm_identifiability.R** | The exponent of the blend, and the target used for cross-validation. |
| **26_area_blend_real.R** | Blending against rescaling for selecting areas on real ranges. |

### Bookkeeping

| Script | Purpose |
|---|---|
| **19_build_si_tables.R** | Assemble Supplementary Tables S1 to S11 from committed result tables. Run after the analyses it aggregates. |
| **20_package_citations.R** | Record package versions with `renv` and generate package citations. |

---

## `R/` helper functions

**Data preparation**
- `iucn_to_sparse.R`, `birdlife_to_sparse.R`: rasterize range maps to species-by-cell Parquet.
- `update_avonet_names.R`: reconcile AVONET and BirdLife names with the McTavish taxonomy.
- `correct_longevity.R`: correct erroneous sub-year maximum longevities in the mammal trait table.
- `rescale_multiphylo.R`: turn a set of time-scaled trees into trait-scaled trees.
- `download_wdpa.R`, `protected_area_cells.R`, `pa_coverage.R`: protected-area polygons, the cells they cover, and the coverage baseline.

**Metrics**
- `make_diversity_metric_rasters_fast.R`: per-cell PD, PDI and FRic.
- `compute_full_edfu.R`: per-species distinctiveness and uniqueness (see above).
- `compute_real_rate_cv.R`: among-branch rate variation of the real bird and mammal trees.
- `compute_baseline_gradient_byrep.R`: per-tree latitudinal slopes for the baselines in the single-trait gradient figure.
- `area_fd_metrics.R`, `spatial_endemism.R`: functional-diversity and endemism metrics for sets of cells.
- `reduce_traits_pca.R`, `robust_convhulln.R`: principal-axis reduction for the functional space, and a convex-hull volume that fails safely.

**Surrogacy and greedy selection** (adapted from Mazel et al. 2018)
- `calc_species_level_surrogacy.R`, `calc_species_level_metric_surrogacy.R`: species-level drivers.
- `random_fd_curve.R`, `maximum_fd_curve.R`, `maximum_pd_curve.R`: accumulation curves. The maximum-FD curve is the upper envelope over `n_penalty` penalty pairs.
- `GreedyFD_v2.R`, `GreedyMMD_v2.R`, `greedy_fric_ceiling.R`: greedy heuristics with incremental distances.
- `tune_n_penalty.R`: choose `n_penalty` where the functional-diversity ceiling plateaus.
- `get_aucs.R`: area under each accumulation curve.
- `build_cbs.R`, `greedy_area_pd.R`, `greedy_area_fd.R`, `greedy_area_coverage.R`, `calc_area_level_surrogacy.R`, `endemism_surrogacy.R`, `dendro_fd_surrogacy.R`: area-level counterparts.
- `leave_k_out_surrogacy.R`: helpers for the trait-coverage experiment.

**Simulations**
- `simulate_incomplete_traits.R`: the generative engine (tree, rate variation, trait pool, hidden traits).
- `simulate_three_way.R`: one replicate scoring every description; `eval_target = "heldout"` scores against the unmeasured traits only.
- `simulate_three_way_area.R`, `simulate_tucker_pdfd.R`, `collapse_resolution.R`: area-level, trait-number and phylogenetic-resolution variants.
- `estimate_phase_shares.R`: how often each description is preferred, from the uniform designs.

**Figures and tables**
- Builders are listed in the tables above. `palette.R` holds the shared colour palette.
- `build_species_shift_data.R`: the per-species table behind Fig. 6c,d.
- `fetch_species_photos.R`, `apply_photo_overrides.R`: fetch openly licensed species images and apply hand-picked replacements, so that none carries a share-alike licence. The examples in Fig. 6c,d are limited to one species per genus (`build_fig_species_shift.R`); `fetch_species_photos.R <list> append` fetches only species not yet in the credits table.
- `seabird_trait_space_check.R`: where the excluded seabirds sit in the bird trait space (share of convex-hull vertices, hull volume without them, trait ranges), quoted in the Supplementary Methods. Writes `tables/seabird_trait_space_check.csv`.
- `pa_coverage_threshold_sensitivity.R`: the protected-area baseline at a 1 percent cell-coverage threshold. Writes `tables/area_pa_coverage_baseline_1pct.csv`.
- `ggeulerr.R`, `format_for_euler.R`: Euler diagrams of hotspot overlap (script 06).
- Not used in the manuscript, kept as alternatives: `build_fig1_concept.R` (an earlier Fig. 1), `build_fig_hotspot_maps.R` (candidate maps), `area_fd_curve.R` (draft), `calc_auc.R` (older integration).

---

## Data sources

| Dataset | Use | Source |
|---------|-----|--------|
| IUCN mammal range maps | Mammal distributions | IUCN Red List of Threatened Species, version 2024-2 (downloaded 4 March 2025; https://www.iucnredlist.org) |
| BirdLife International range maps | Bird distributions | BirdLife International and Handbook of the Birds of the World, Bird species distribution maps of the world, version 2024.2 (downloaded 27 February 2025; http://datazone.birdlife.org/species/requestdis) |
| Amniote Trait Database (Myhrvold et al. 2015) | Shared traits and mammal life history | Published dataset |
| AVONET (Tobias et al. 2022) | Bird morphological traits | Published dataset |
| McTavish et al. global bird phylogeny | Bird time-scaled trees | via the `clootl` R package |
| VertLife mammal phylogeny (Upham et al. 2019) | Mammal time-scaled trees | via the `rtrees` R package |
| Mammal molecular tree (Upham et al. 2019, DNA-only) | Molecular benchmark | `phylogenies/mammal_molecular_tree.newick` |
| Mazel et al. (2018) data and code | Replication | https://github.com/FloMazel/FD_PD_Max |
| Faurby and Svenning (2015) mammal trees; Jetz et al. (2012) bird trees | Replication (script 31) | Obtained from the original publications and placed in `phylogenies/external/` (not committed) |
| World Database on Protected Areas | Protected-area baseline | https://www.protectedplanet.net/ (August 2026 release; IUCN categories I and II) |

Range maps from the IUCN Red List and BirdLife International may not be redistributed and are not
in this repository. Request them from the providers.

---

## Software requirements

Analyses were run in R 4.4.1. Exact package versions are in [renv.lock](renv.lock).

- **Spatial and data:** `sf`, `terra`, `tidyterra`, `wdpar`, `arrow`, `tidyverse`, `readxl`
- **Phylogenetics and traits:** `ape`, `caper`, `phytools`, `phangorn`, `PhyloMeasures`, `funrar`, `fundiversity`, `FD`, `geometry`, `FNN`, `mvMORPH`, `traittree` (with its dependency `Rphylopars`)
- **Trees and taxonomy:** `rtrees`, `clootl`
- **Statistics:** `mgcv`, `Matrix`
- **Parallel and utility:** `parallel`, `foreach`, `doParallel`, `future`, `renv`, `citeR`
- **Plotting:** `ggplot2`, `patchwork`, `ggpubr`, `ggforce`, `ggbump`, `ggrepel`, `eulerr`, `scales`, `colorspace`, `magick`

Install the packages that are not on CRAN first:

```r
install.packages("rtrees", repos = c(rtrees = "https://daijiang.r-universe.dev",
                                      CRAN   = "https://cloud.r-project.org"))
devtools::install_github("eliotmiller/clootl")
devtools::install_github("bmaitner/traittree@27bb9bb9382569e970ee1a6d46627512d46bb58a")
```

The `traittree` line installs the development version the analyses were run with (0.0.0.9000,
commit `27bb9bb`), which is also the version recorded in `renv.lock`. The first release, 0.1.0,
is on CRAN (`install.packages("traittree")`; https://CRAN.R-project.org/package=traittree;
archived at https://doi.org/10.5281/zenodo.24693544). It implements the same method and reproduces the
committed trees exactly when given the same inputs and settings (checked on replicate tree 1 of
each taxon). It adds two arguments to `scale_branches_multidimensional`, `scale_traits` and
`pheno_error`, whose defaults differ from the earlier behaviour, so the pipeline scripts expect
the pinned commit. `32_posterior_draw_sensitivity.R` is the one script that uses the release.

Scripts 10 and 10b `source()` functions from the Mazel et al. `FD_PD_Max` repository at run time,
so the species-level surrogacy analyses need an internet connection.

`31_mazel_replication.R` uses a local copy of that repository, included here as a git submodule at
`external/FD_PD_Max`. Fetch it when cloning:

```bash
git clone --recurse-submodules https://github.com/MaitnerLab/functional_phylogenetic_rarity
```

In an existing clone:

```bash
git submodule update --init
```

---

## Reproducing the analysis

1. Open the project via `functional_phylogenetic_rarity.Rproj`. Paths are relative to the project
   root.
2. Obtain the raw data listed above and place them where scripts 01 and 03 expect them
   (`spatial_data/`, `trait_data/`).
3. Run the scripts in the order given under [Run order](#run-order), which differs in places
   from the order of the script numbers. Most scripts skip work that is already done, so partial
   re-runs are cheap.
4. The simulations (`18*`) need no empirical data. Each driver is deterministic and resumable,
   and the figures can be rebuilt from the committed `tables/sim_three_way_*.csv` without
   re-running anything.
5. Figures and tables that depend only on committed results can be rebuilt directly, for example
   `Rscript R/build_fig5_final.R` or `Rscript 19_build_si_tables.R`.

The empirical pipeline is heavy (100 replicate trees, global 100 km grids). Several steps expose
parallel and memory options (`ncores`, `future::plan`, optional reduction of traits to principal
axes).

## Known limitations

- **Memory limits the surrogacy runs.** Each worker holds a species-by-species distance matrix
  (about 260 MB for mammals, 800 MB for birds), so memory and not core count is the constraint.
  Too many workers fail with `Error in unserialize(...): error reading from connection`. Core
  counts are set per taxon in script 10; lower them if a run fails this way.
- **Convex-hull richness is intractable in many dimensions**, which is why the unique trait sets
  are reduced to a few principal axes for the functional space. The phylogeny is always rescaled
  on the raw standardized traits.
- **`n_penalty` must match the trait space it was tuned in.** It is tuned separately for the
  shared and the reduced unique traits. Delete `surrogacy/tuning/*_n_penalty_tuning.rds` to
  re-tune if the trait set changes.
- **Results depend on the traits chosen and on ancestral reconstruction.** This is examined in
  the simulations, the trait-coverage experiment (script 21) and the posterior-draw sensitivity
  analysis (script 32).
- **One mammal in the phylogeny occupies no grid cell** (*Peromyscus dickeyi*). It is included in
  species-level analyses and absent from spatial ones.

---

## Citation

If you use this code, please cite the manuscript and the `traittree` package:

> Maitner, B. (2026). traittree: Scale Phylogenies by Phenotypic Change. R package version 0.1.0.
> https://CRAN.R-project.org/package=traittree. https://doi.org/10.5281/zenodo.24693543

The Zenodo DOI covers every version of the package; release 0.1.0 itself is
https://doi.org/10.5281/zenodo.24693544. Analysis code is released under the MIT License
(© 2026 MaitnerLab).

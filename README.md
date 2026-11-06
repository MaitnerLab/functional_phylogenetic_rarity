# functional_phylogenetic_rarity

Analysis code for a manuscript (in prep., targeted at *Nature Communications*) that introduces
a method for re-scaling phylogenetic branch lengths to reflect **inferred amounts of phenotypic
(trait) evolution** rather than time, and asks how that choice changes what we learn about
biodiversity and how we prioritize it for conservation.

- **Authors:** Brian S. Maitner, William Pearse, Cristian Roman-Palacios, Patrick
  Roehrdanz, Brian J. Enquist, Michael J. Sanderson
- **Companion R package (`traittree`):** https://github.com/bmaitner/traittree
- **Code repository:** https://github.com/MaitnerLab/functional_phylogenetic_rarity
- **License:** MIT (see [LICENSE](LICENSE))

---

## Background

Phylogenetic distances are widely used in ecology and conservation as a proxy for how
different species are. That use rests on the assumption that branch lengths in units of
**time** (or molecular divergence) track the amount of **phenotypic** evolution along
those branches — an assumption that often fails because rates of trait evolution vary
among lineages.

This project takes the second of the two approaches described by Cadotte et al. (2013):
instead of combining functional and phylogenetic distances into one metric, it
**transforms branch lengths** so that each branch reflects the inferred amount of trait
change along it. Ancestral states are reconstructed under a Brownian-motion model (via
`Rphylopars`, which handles multiple correlated and partially missing traits), and every
branch length is replaced by the absolute difference in reconstructed trait values at its
two ends. The result is a **trait-scaled phylogeny** whose topology is identical to the
original **time-scaled phylogeny** but whose branch lengths represent phenotypic
divergence.

Two contrasts run through the whole analysis:

| Term | Meaning |
|------|---------|
| **Time-scaled** phylogeny | Original branch lengths in units of time. |
| **Trait-scaled** phylogeny | Branch lengths re-scaled to inferred phenotypic evolution (`traittree::scale_branches_multidimensional`). |
| **Shared traits** | The two traits reasonably covered for *both* birds and mammals (adult body mass, litter/clutch size). Used for like-for-like cross-taxon comparison. |
| **Unique traits** | Richer, taxon-specific trait sets (AVONET morphology for birds; life-history for mammals). |

### The three questions

1. **Latitudinal diversity gradient (Case Study 1).** How do global patterns of
   phylogenetic diversity change under trait- vs. time-scaled branches? Finding: tropics
   are a *cradle* of lineages but temperate regions are a *cradle of functional
   diversity* — trait-scaled diversity is relatively higher in the temperate zone.
2. **Conservation prioritization (Case Study 2).** How does the branch-length choice
   change which *places* and which *species* are prioritized (via PD and Evolutionary
   Distinctiveness)? Finding: spatial priorities shift moderately; species priorities
   shift dramatically, and trait-scaled ED tracks functional uniqueness far better than
   time-scaled ED.
3. **When is each prioritization tool preferable (simulations)?** Controlled simulations
   map which tool — time-scaled PD, trait-scaled PD, or direct functional diversity — best
   recovers the *true* (full) functional space across two axes any study faces: how strongly
   trait-evolution rates vary among branches, and how completely traits are measured. When
   traits are sparsely measured, trait- and even time-scaled phylogenetic metrics can recover
   total functional diversity as well as, or better than, the incompletely-sampled functional
   metric itself; the result is robust to the evolutionary model, tree shape, trait number,
   and a spatial (area-level) formulation (Fig. 2, Supplementary Figs. S1–S7).

### Metrics used

- **PD / PDI** — Faith's phylogenetic diversity and the richness-standardized
  phylogenetic diversity index (per grid cell).
- **FRic (FD)** — functional richness (convex-hull volume in trait space, per grid cell).
- **ED** — evolutionary distinctiveness (per species).
- **MPD / NND** — mean and nearest-neighbour pairwise distance on a tree (per species).
- **FU / FDist** — functional uniqueness (`Ui`) and global functional distinctiveness
  (`global_di`) from `funrar` (per species).
- **Occupied-bin richness / dendrogram FD** — trait-space occupancy (filled bins per axis)
  and the total branch length of a UPGMA trait dendrogram, the two additional functional-amount
  metrics used in the area-level surrogacy analyses (11, 14).
- **Functional / phylogenetic endemism** — range-weighted endemism used in the area-level
  endemism surrogacy (12).

Every phylogenetic metric is computed on both the time-scaled and the trait-scaled tree,
so each species/cell gets a `_time` and a `_trait` value that can be compared against the
purely functional metrics.

---

## Repository structure

```
functional_phylogenetic_rarity/
├── 01_prep_spatial_data.R … 09_comparisons_with_molecular_phylogenies.R   # Empirical case studies
├── 10_species_level_surrogacy.R        # Species-level PD→FD surrogacy
├── 11_… 12_… 13_area_*_surrogacy.R     # Area-level surrogacy (FRic/occbin, endemism, dendrogram FD)
├── 14_latitude_gradient.R              # Latitudinal gradient + Fig. 4 panels
├── 15_single_trait_gradient.R          # Single-trait robustness of the poleward shift
├── 16_si_sensitivity_analyses.R        # Metric-sensitivity checks
├── 17_molecular_benchmark_summary.R    # Molecular-tree benchmark
├── 18_… through 18l_*.R                # Simulation suite (Fig. 2 + Supplementary Figs. S1–S7)
├── 19_build_si_tables.R                # Builds all Supplementary Tables (runs last, aggregates the rest)
├── 20_package_citations.R              # renv lockfile + package citations
├── R/                             # Helper functions sourced by the drivers (incl. download_wdpa.R)
├── superseded/                    # Retired scripts + figures/ kept for provenance only (not in the pipeline)
├── phylogenies/                   # Time-scaled & trait-scaled trees (see gitignore note)
├── trait_data/                    # Trait tables (raw DBs are gitignored)
├── spatial_data/                  # Range maps → tidy species×cell parquet (raw gitignored)
├── simulation_outputs/            # Cached .RDS from the earlier simulation experiments
├── surrogacy/                     # Accumulation-curve parquets, + tuning/ (n_penalty sweeps)
├── figures/                       # Manuscript figures (.jpg / .svg / .png / .pdf)
├── tables/                        # Correlation / summary / simulation tables (.csv), package .bib
├── LICENSE
└── README.md
```

> **Note on tracked data.** Large raw inputs are intentionally **not** committed (see
> [.gitignore](.gitignore)): raw IUCN/BirdLife range maps
> (`spatial_data/{mammals,birds,countries}`), the raw trait databases
> (`trait_data/{Amniote_trait_db,Avonet,Pantheria,Phylacine}`), the downloaded bird trees
> (`phylogenies/mctavish_bird_trees`), and all heavy generated intermediates
> (`spatial_data/output/`, `novelty_data/`). You must obtain the raw data from the sources
> below and re-run the pipeline to regenerate these. Committed outputs (`figures/`,
> `tables/`, `simulation_outputs/`, `surrogacy/`) let you inspect results without a full
> re-run.

---

## Analysis pipeline

The numbered scripts at the repository root form the pipeline and are meant to be run in
order. Each sources helper functions from `R/`. Both **birds** and **mammals** are
processed, for both the **shared** and **unique** trait sets.

| Script | Purpose |
|--------|---------|
| **01_prep_spatial_data.R** | Rasterize IUCN (mammal) and BirdLife (bird) range maps onto a 100 km equal-area template and convert to tidy species×cell Parquet. Filters presence/origin/seasonality codes and drops marine taxa (seals, pelagic seabirds, etc.). Uses `R/iucn_to_sparse.R` and `R/birdlife_to_sparse.R`; reconciles BirdLife↔McTavish bird taxonomy via `clootl`. |
| **02_prep_phylogenies.R** | Build the time-scaled phylogenies: mammal synthesis trees via `rtrees` (`random_below_basal`, 100 replicates), bird trees sampled from the McTavish et al. global bird phylogeny via `clootl` (100 trees). Saved to `phylogenies/{mammal,bird}_trees.rds`. |
| **03_prep_traits.R** | Assemble and clean trait tables. Defines the **shared** traits (body mass + litter size, from the Amniote Trait Database) and the **unique** trait sets (mammal life-history from Amniotes ≥25% coverage; bird morphology from AVONET), dropping traits that are strongly correlated (>0.8) or poorly covered, and log-transforming skewed traits. Uses `R/update_avonet_names.R`. |
| **04_prep_trait_scaled_phylogenies.R** | Convert each time-scaled tree into a **trait-scaled** tree with `R/rescale_multiphylo.R` → `traittree::scale_branches_multidimensional`. Writes scaled trees and z-scaled trait tables under `phylogenies/output/` and `trait_data/output/`. |
| **04c_prune_birds_to_mapped.R** | Restrict every bird phylogeny and imputed trait table to the 10,048 species with range maps (the McTavish tree is complete; the 969 other tips are excluded seabirds and taxa without a BirdLife polygon), so species-level and area-level bird analyses, and birds and mammals, use the same species. Trait-scaled branch lengths are pruned with `ape::keep.tip`, not refitted; full-tree originals are archived once under `*_full_tree`. Run after 04/04b and before any species-level script. |
| **05_make_diversity_metric_rasters.R** | For every grid cell, compute PD, PDI (time- and trait-scaled) and FRic across all tree replicates, writing per-cell Parquet to `spatial_data/output/pd_and_fd_tidy/`. Uses `R/make_diversity_metric_rasters_fast.R` (`PhyloMeasures::pd.query`, `fundiversity::fd_fric`). Optional PCA reduction of traits for speed. |
| **06_analyze_spatial_data.R** | **Case Study 1 + spatial part of Case Study 2.** Average metrics across replicates into rasters; compute Pearson and rank correlations among richness / PD(time) / PD(trait) / FD → `tables/spatial_metric_*correlations_*.csv`; build difference maps, 95th-percentile hotspot maps, and hotspot-overlap Euler diagrams (`R/ggeulerr.R`, `R/format_for_euler.R`). Produces the PD/PDI/FRic map figures. |
| **07_species_level_prioritization.R** | For every species compute ED, MPD, NND (time & trait), plus functional uniqueness and distinctiveness, across all replicates, via `R/calculate_novelty.R`. Writes per-species Parquet to `novelty_data/output/`. |
| **08_analyze_species_prioritizations.R** | **Species part of Case Study 2.** Average and rank the species metrics; correlate functional vs. phylogenetic rankings (Pearson + Spearman, full and complete-case) → `tables/*_novelty_*correlations*.csv`, `tables/mean_*_novelty.csv`; density plots of FU vs ED and FD vs MPD; highlight species where phylogeny is a poor functional surrogate. Uses `R/get_rank_variation.R`. |
| **09_comparisons_with_molecular_phylogenies.R** | Benchmark time- and trait-scaled trees against a **true molecular** mammal tree (`phylogenies/mammal_molecular_tree.newick`) as functional surrogates, restricted to overlapping species with no imputation. Caches to `novelty_data/output/molecular_v_time_v_traits/`. |
| **10_species_level_surrogacy.R** | Quantify how efficiently maximizing PD captures functional diversity (surrogacy, following Mazel et al. 2018) via `R/calc_species_level_surrogacy.R`, for mammals + birds × shared + unique traits, plus a combined summary. For each replicate it builds four FD (convex-hull) accumulation curves — random, maximum-FD, and max-PD on the time and trait trees — and computes surrogacy = (AUC_maxPD − AUC_random)/(AUC_maxFD − AUC_random). The maximum-FD curve is the **upper envelope** of `GreedyFD` over `n_penalty` penalty pairs; `n_penalty` is not hard-coded but chosen by a tuning sweep (`R/tune_n_penalty.R`), tuned **separately for each taxon × trait-set** (mammal/bird × shared/unique — four sweeps), since the plateau depends on species count and dimensionality. Unique-trait hulls are computed in a PCA-reduced space (`R/reduce_traits_pca.R`, 70% variance) because convex-hull FRic is intractable in high dimensions. Outputs curve parquets + per-sweep tuning tables/plots under `surrogacy/tuning/`. |
| **10b_species_level_surrogacy_birds.R** | Bird half of script 10, re-run on the pruned trees from 04c with the n_penalty already tuned in script 10; writes `surrogacy/birds/*/surrogacy_output.RDS` and `tables/species_level_surrogacy_summary.csv`. |
| **11–13_area_\*_surrogacy.R** | **Area-level surrogacy.** Greedily select 100 km grid cells (each contributing its whole assemblage) to maximize PD on the time- vs. trait-scaled tree, from scratch, with a World Database on Protected Areas (WDPA) coverage baseline. **11** scores against convex-hull and occupied-bin functional richness; **12** against functional endemism in hotspot and complementarity framings (`R/spatial_endemism.R`); **13** against a trait-dendrogram functional-diversity metric with a species-richness baseline that exposes the richness confound. Use `R/greedy_area_pd.R`, `R/greedy_area_coverage.R`, `R/area_fd_metrics.R`, `R/build_cbs.R`. Their per-replicate caches (`surrogacy_area*/`) feed the Fig. 6, Fig. S9, and Fig. S14 builders. |
| **14_latitude_gradient.R** | Latitudinal gradient: per-cell PD/PDI against distance from the equator on both trees; writes the slope table (`tables/latitude_gradient_slopes.csv`, later consumed by script 19) and the Fig. 4 latitude panels. |
| **15_single_trait_gradient.R** | Robustness of the poleward functional-diversity shift to which single trait is used to rescale the tree (the single-trait-gradient SI figure). |
| **16_si_sensitivity_analyses.R** | Metric-sensitivity checks: occupied-bin resolution (bins per axis) and dendrogram clustering method. Writes `tables/occbin_bin_sensitivity.csv` and the dendrogram-robustness table. |
| **17_molecular_benchmark_summary.R** | Molecular-tree benchmark: correlate evolutionary distinctiveness with functional uniqueness on the **time-scaled**, **molecular** (Upham et al. 2019 DNA-only mammal tree), and **trait-scaled** trees, over the overlapping species only. |
| **18_… through 18l_… (simulation suite)** | The controlled simulations behind **Figure 2** and Supplementary Figs. S1–S7. Engines `R/simulate_incomplete_traits.R` and `R/simulate_three_way.R`; drivers sample the rate-variation × sampling-completeness plane and the `R/build_fig_sim_phase_*.R` builders render the phase diagrams. See **Simulations** below. All resumable (checkpoint to `tables/sim_three_way_*_raw.csv`). |
| **19_build_si_tables.R** | Assemble every Supplementary Table (S1–S11) as presentation-ready CSVs from the committed result CSVs. Runs **after** every analysis it aggregates (surrogacy, gradients, sensitivity, molecular benchmark, simulations) — the single place SI tables are generated. |
| **20_package_citations.R** | Reproducibility bookkeeping: record exact installed package versions with `renv` (`renv.lock`) and generate BibTeX for every package used with `citeR` / `knitr::write_bib` (`tables/r_packages.bib`, `tables/r_packages_used.csv`). |
| _(superseded)_ | An earlier simulation experiment and a model-comparison simulation were superseded by the `18*` suite above and moved to `superseded/` (`X_old_unmeasured_characters.R`, `X_old_model_comparison.R`); kept for provenance only, not part of the numbered pipeline. |

### Simulations (`18*`)

The simulation suite maps the *preferred prioritization tool* — time-scaled PD, trait-scaled
PD, or direct functional diversity — across the two axes any real study faces: how strongly
trait-evolution rates vary among branches, and how completely traits are measured. Each tool
is scored by the area under its functional-accumulation curve in the **full** trait space,
including traits that were never "measured", so a phylogenetic tool can win by standing in for
the unmeasured dimensions.

- **18c / 18d / 18e** — broad, adaptive, and high-CV sampling of the plane behind **Figure 2** (`R/build_fig_sim_phase_continuous.R`).
- **18f** — robustness to the trait-evolution model (Brownian motion, Ornstein–Uhlenbeck, early burst, two-rate, rate-as-a-trait); `R/build_fig_sim_phase_models.R`.
- **18h / 18i / 18j / 18l** — robustness to among-trait rate correlation, number of traits, phylogeny-generating model, and PCA-axis reduction; the matching `R/build_fig_sim_phase_{ratecorr,ntraits,treegen,pca}.R` builders.
- **18g** — area-level (spatial) version with simulated ranges, following Rangel et al. (2007); `R/build_fig_sim_phase_area.R`.
- **18k** — Tucker-style convergence of phylogenetic and functional dispersion as trait count grows; `R/build_fig_tucker_pdfd.R`.
- **18b / 18** — earlier three-way prototype and the incomplete-traits grid the suite grew out of.

All drivers are deterministic and resumable (per-chunk checkpoints), writing raw rows to
`tables/sim_three_way_*_raw.csv`.

---

## `R/` helper functions

**Data preparation**
- `iucn_to_sparse.R`, `birdlife_to_sparse.R` — rasterize range maps to tidy species×cell Parquet.
- `update_avonet_names.R` — reconcile AVONET/BirdLife names to the McTavish bird taxonomy.
- `download_wdpa.R` — one-off download of the World Database on Protected Areas (run standalone; used by 11's protected-area baseline).
- `rescale_multiphylo.R` — turn a `multiPhylo` of time trees into trait-scaled trees (wraps `traittree`).

**Metric computation**
- `make_diversity_metric_rasters_fast.R` — per-cell PD/PDI/FRic (spatial metrics).
- `calculate_novelty.R` — per-species ED/MPD/NND/FU/FDist (species metrics).

**Surrogacy / greedy optimization** (adapted from Mazel et al. 2018)
- `calc_species_level_surrogacy.R` — parallel driver producing the four FD/PD accumulation curves and returning `$aucs`, per-replicate `$surrogacy_scores`, and a cross-replicate `$summary`. Args include `n_penalty` (max-FD envelope size), `n_reps` (replicate cap for testing), `pca_variance` (reduce trait dimensionality for the hull, unique traits), and `ncores`.
- `random_fd_curve.R`, `maximum_fd_curve.R`, `maximum_pd_curve.R` — random and maximized accumulation curves. `maximum_fd_curve` builds the **upper envelope** of convex-hull volume over `n_penalty` penalty pairs (nested draws → monotone in `n_penalty`).
- `GreedyFD_v2.R`, `GreedyMMD_v2.R` — greedy heuristics for max-FD and max-min phylogenetic dispersion, re-written with **incremental min-distances** (O(n²) not O(n³)) and an optional precomputed distance/cophenetic matrix; both accept `verbose`.
- `tune_n_penalty.R` — `tune_n_penalty()` sweeps `n_penalty` and records the FD ceiling / surrogacy (resumable, early-stops at the plateau); `select_n_penalty()` returns the smallest `n_penalty` at which the ceiling has plateaued; `plot_n_penalty_tuning()` plots the sweep with the chosen value marked.
- `reduce_traits_pca.R` — reduce continuous traits to leading principal axes (retain X% variance) for the FD hull only. Used for the high-dimensional *unique*-trait runs; the phylogeny stays raw-trait, so this is outside the Uyeda et al. (2015) PCA critique.
- `get_aucs.R` (used) / `calc_auc.R` (older, superseded) — area-under-curve integration.
- `robust_convhulln.R` — convex-hull volume; muffles Qhull warnings (keeping the volume) and returns 0 when no hull exists.

**Area-level surrogacy** (11–14)
- `build_cbs.R` — build the simulated/observed community-by-species matrix on the 100 km grid.
- `greedy_area_pd.R`, `greedy_area_coverage.R` — greedy cell selection maximizing PD (time/trait tree) or raw coverage (the richness baseline).
- `area_fd_metrics.R` — the functional-amount metrics a cell set is scored against (convex-hull FRic, occupied-bin richness, dendrogram FD).
- `spatial_endemism.R` — phylogenetic and functional endemism used by script 12.

**Simulations** (the `18*` suite)
- `simulate_incomplete_traits.R` — the generative engine: simulate a tree and correlated BM traits under a chosen model with among-branch rate heterogeneity, hide a subset of traits, and evaluate each tool against the full trait space. Exposes `among_trait_rho` (cross-trait rate correlation) and `tree_gen` (tree-generating model) for the sensitivity runs.
- `simulate_three_way.R` — wraps the engine into one three-way replicate (time-PD vs trait-PD vs direct-FD scored by full-space AUC).
- `simulate_three_way_area.R` — the spatial twin: simulate ranges on a grid (phylo-structured centroids following Rangel et al. 2007) and score cell-selection tools, including a strict richness comparator.
- `simulate_tucker_pdfd.R` — community-level phylogenetic-vs-functional dispersion correlation as a function of trait count (script 18k).
- _Superseded:_ the earlier correlation-based simulation helpers (`simulate_correlations*.R`, `simulate_correlation_gradient*.R`, `simulate_metric_surrogacy.R`, `metric_surrogacy_from_trees.R`, `simulate_area_ranged.R`) are no longer part of the pipeline and now live in `superseded/` alongside the scripts that used them, for provenance only.

**Figure builders** (figure numbers follow the submitted manuscript)
- `build_fig1_concept.R` — the branch-rescaling schematic (**Fig. 1**).
- `build_fig_sim_phase_{continuous,models,ratecorr,ntraits,treegen,pca,area}.R` — render the phase-diagram figures (**Fig. 2** and **Supplementary Figs. S1–S6**) from the cached `sim_three_way_*` rows.
- `build_fig3_surrogacy.R` — species-level accumulation curves and surrogacy intervals (**Fig. 3**).
- `build_fig4_combined.R` — PD/PDI trait-minus-time difference maps plus latitude scatters (**Fig. 4**); `build_fig4_maps.R` writes the underlying per-tree maps (**Fig. S10**).
- `build_fig5_final.R` — ED versus functional uniqueness (**Fig. 5**), plus the ED reshuffle (**Fig. S12**) and shared-trait (**Fig. S13**) panels; `build_fig5_conservation.R` / `build_fig5_variants.R` are earlier variants of the same panel.
- `build_fig_area_summary.R` — area-level surrogacy summary with the species-richness baseline, taxon-specific trait sets only (**Fig. 6**).
- `build_fig_si_area_summary.R` — the same summary across **both** trait sets (**Fig. S14**), from the same per-replicate caches written by scripts 11–13.
- `build_fig_area_curves.R` — area-level accumulation curves for one replicate (**Fig. S9**).
- `build_fig_tucker_pdfd.R` — the Tucker convergence figure (**Fig. S7**).
- `build_fig_saturation.R` — the convex-hull saturation schematic (**Fig. S8**).
- `build_fig_single_trait_gradient.R` — single-trait latitudinal gradients (**Fig. S11**).
- `palette.R` — the shared colour palette (time / trait / functional / richness) used across all figures.

**Plotting**
- `ggeulerr.R`, `format_for_euler.R` — area-proportional Euler diagrams of hotspot overlap.
- `get_rank_variation.R` — across-replicate variability of metrics and ranks.

---

## Data sources

| Dataset | Use | Source |
|---------|-----|--------|
| IUCN mammal range maps | Mammal distributions | IUCN Red List of Threatened Species, version 2024-2 (downloaded 4 March 2025; https://www.iucnredlist.org) |
| BirdLife International range maps | Bird distributions | BirdLife International and Handbook of the Birds of the World, Bird species distribution maps of the world, version 2024.2 (http://datazone.birdlife.org/species/requestdis) |
| Amniote Trait Database (Myhrvold et al. 2015) | Shared traits + mammal life history | Published dataset |
| AVONET (Tobias et al. 2022) | Bird morphological traits | Published dataset |
| McTavish et al. global bird phylogeny | Bird time trees | via `clootl` R package |
| `rtrees` mammal synthesis | Mammal time trees | `rtrees` R package (daijiang.r-universe.dev) |
| Mammal molecular tree | Molecular benchmark (script 9) | `phylogenies/mammal_molecular_tree.newick` |
| World Database on Protected Areas | Conservation overlap | https://www.protectedplanet.net/ (August 2026 release; IUCN cat. I–II) |

---

## Software requirements

R (≥ 4.1 recommended, for the native `|>` pipe). Key packages:

- **Spatial/data:** `sf`, `terra`, `tidyterra`, `wdpar`, `arrow`, `tidyverse` (`dplyr`, `readr`, `tidyr`, `ggplot2`), `readxl`
- **Phylogenetics/traits:** `ape`, `caper`, `phytools`, `phangorn`, `PhyloMeasures`, `funrar`, `fundiversity`, `FD`, `geometry`, `FNN`, `mvMORPH`, `traittree` (+ its dependency `Rphylopars`)
- **Trees & taxonomy:** `rtrees`, `clootl`
- **Statistics:** `mgcv` (GAM phase-diagram smoothing), `Matrix`
- **Parallel/utility:** `parallel`, `foreach`, `doParallel`, `future`, `renv`, `citeR`
- **Plotting extras:** `eulerr`, `ggforce`, `ggpubr`, `ggbump`, `patchwork`, `scales`, `colorspace`, `magick`

Install the two non-CRAN packages first:

```r
install.packages("rtrees", repos = c(rtrees = "https://daijiang.r-universe.dev",
                                      CRAN   = "https://cloud.r-project.org"))
devtools::install_github("eliotmiller/clootl")
devtools::install_github("bmaitner/traittree")
```

Two helper scripts also `source()` functions directly from the Mazel et al. `FD_PD_Max`
GitHub Gist at run time, so an internet connection is needed for the surrogacy analyses.

---

## Reproducing the analysis

1. Open the project via `functional_phylogenetic_rarity.Rproj` (paths are relative to the
   project root).
2. Obtain the raw data listed above and place them in the `spatial_data/` and
   `trait_data/` locations expected by scripts 1 and 3.
3. Run the numbered scripts `01_…` → `20_…` in order. Scripts 01–09 are the empirical case
   studies; 10–13 the species- and area-level surrogacy analyses; 14–15 the latitudinal and
   single-trait gradients; 16–17 the sensitivity and molecular-benchmark summaries; 18 (with
   `18b`–`18l`) the simulation suite; 19 assembles the SI tables (after everything it
   aggregates) and 20 records package versions/citations. Most scripts skip work that is
   already done (they check for existing output files), so partial re-runs are cheap; pass
   `overwrite = TRUE` to force recomputation.
4. The simulations (`18*`) are self-contained: each driver is deterministic and resumable and
   writes raw rows to `tables/sim_three_way_*_raw.csv`, so Fig. 2 and Supplementary Figs.
   S1–S7 can be regenerated (via the `R/build_fig_*` builders) without the empirical data.

The pipeline is computationally heavy (100 tree replicates × global 100 km grids). Several
steps expose parallel and memory options (`future::plan`, `options(future.globals.maxSize=…)`,
`ncores`, optional PCA reduction of traits) — tune these to your machine.

## Known limitations

- **Surrogacy is memory- and dimension-bound.** Each surrogacy worker holds an n×n
  distance/cophenetic matrix whose size scales with **species count, not trait
  dimensionality** (~260 MB at ~5,700 mammal species, ~800 MB at ~10,000 bird species), so
  **memory, not cores, is the binding constraint** — too many workers OOM and die with
  `Error in unserialize(...): error reading from connection`. Core counts are therefore set
  per taxon in 10 (`ncores_mammal ≈ 4`, `ncores_bird ≈ 2`), applied to both the
  shared and unique runs; drop further if a run still OOMs. Convex-hull FRic is also
  intractable in high dimensions, which is why the unique-trait runs reduce to a few PCA
  axes (`pca_variance`) for the hull (this makes the unique runs' per-worker footprint match
  the shared runs', so the split is by taxon rather than by trait set).
- **`n_penalty` must match the trait space it was tuned in.** It is tuned separately for
  shared (raw 2-D) and unique (PCA-reduced) traits; re-tune (delete the relevant
  `surrogacy/tuning/*_n_penalty_tuning.rds`) if the trait set or `pca_variance` changes.
- **Manuscript vs. code scope.** The code covers **both birds and mammals**, multiple trait
  sets, a molecular-tree benchmark, and the full simulation suite; the manuscript draft
  evolves alongside it and may lag the code at any given moment. See [notes.md](notes.md)
  for manuscript updates flagged by the surrogacy work (PCA/PCoA scoping; re-running
  surrogacy numbers under the corrected maximum-FD envelope).
- **Trait coverage & imputation.** Results depend on which traits are included and on
  ancestral-state / missing-data imputation (`Rphylopars`); this is examined directly in
  the simulations (`18*`) and the complete-case re-analyses (scripts 8–9).

---

## Citation

If you use this code, please cite the manuscript (in prep.) and the `traittree` package.
Analysis code is released under the MIT License (© 2026 MaitnerLab).

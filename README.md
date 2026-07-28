# functional_phylogenetic_rarity

Analysis code for the manuscript *"Age ain't nothing but a number: scaling phylogenies
with traits"* (working title **Trait_branches_ms**), which introduces a method for
re-scaling phylogenetic branch lengths to reflect **inferred amounts of phenotypic
(trait) evolution** rather than time, and asks how that choice changes what we learn
about biodiversity and how we prioritize it for conservation.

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
3. **When are phylogenetic surrogates good enough (simulations)?** Under controlled
   birth–death simulations, when traits are only sparsely measured, trait- and even
   time-scaled phylogenetic metrics can recover "true" total functional rarity as well as
   or better than the incompletely-sampled functional metrics themselves.

### Metrics used

- **PD / PDI** — Faith's phylogenetic diversity and the richness-standardized
  phylogenetic diversity index (per grid cell).
- **FRic (FD)** — functional richness (convex-hull volume in trait space, per grid cell).
- **ED** — evolutionary distinctiveness (per species).
- **MPD / NND** — mean and nearest-neighbour pairwise distance on a tree (per species).
- **FU / FDist** — functional uniqueness (`Ui`) and global functional distinctiveness
  (`global_di`) from `funrar` (per species).

Every phylogenetic metric is computed on both the time-scaled and the trait-scaled tree,
so each species/cell gets a `_time` and a `_trait` value that can be compared against the
purely functional metrics.

---

## Repository structure

```
functional_phylogenetic_rarity/
├── 1_prep_spatial_data.R          # Numbered driver scripts — run in order
├── 2_prep_phylogenies.R
├── 3_prep_traits.R
├── 4_prep_trait_scaled_phylogenies.R
├── 5_make_diversity_metric_rasters.R
├── 6_analyze_spatial_data.R
├── 7_species_level_prioritization.R
├── 8_analyze_species_prioritizations.R
├── 9_comparisons_with_molecular_phylogenies.R
├── 10_unmeasured_characters.R
├── 11_species_level_surrogacy.R
├── R/                             # Helper functions sourced by the drivers
├── phylogenies/                   # Time-scaled & trait-scaled trees (see gitignore note)
├── trait_data/                    # Trait tables (raw DBs are gitignored)
├── spatial_data/                  # Range maps → tidy species×cell parquet (raw gitignored)
├── simulation_outputs/            # Cached .RDS from the simulation experiments
├── surrogacy/                     # Accumulation-curve parquet outputs
├── figures/                       # Manuscript figures (.jpg / .svg / .png)
├── tables/                        # Correlation / summary tables (.csv)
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
| **1_prep_spatial_data.R** | Rasterize IUCN (mammal) and BirdLife (bird) range maps onto a 100 km equal-area template and convert to tidy species×cell Parquet. Filters presence/origin/seasonality codes and drops marine taxa (seals, pelagic seabirds, etc.). Uses `R/iucn_to_sparse.R` and `R/birdlife_to_sparse.R`; reconciles BirdLife↔McTavish bird taxonomy via `clootl`. |
| **2_prep_phylogenies.R** | Build the time-scaled phylogenies: mammal synthesis trees via `rtrees` (`random_below_basal`, 100 replicates), bird trees sampled from the McTavish et al. global bird phylogeny via `clootl` (100 trees). Saved to `phylogenies/{mammal,bird}_trees.rds`. |
| **3_prep_traits.R** | Assemble and clean trait tables. Defines the **shared** traits (body mass + litter size, from the Amniote Trait Database) and the **unique** trait sets (mammal life-history from Amniotes ≥25% coverage; bird morphology from AVONET), dropping traits that are strongly correlated (>0.8) or poorly covered, and log-transforming skewed traits. Uses `R/update_avonet_names.R`. |
| **4_prep_trait_scaled_phylogenies.R** | Convert each time-scaled tree into a **trait-scaled** tree with `R/rescale_multiphylo.R` → `traittree::scale_branches_multidimensional`. Writes scaled trees and z-scaled trait tables under `phylogenies/output/` and `trait_data/output/`. |
| **5_make_diversity_metric_rasters.R** | For every grid cell, compute PD, PDI (time- and trait-scaled) and FRic across all tree replicates, writing per-cell Parquet to `spatial_data/output/pd_and_fd_tidy/`. Uses `R/make_diversity_metric_rasters_fast.R` (`PhyloMeasures::pd.query`, `fundiversity::fd_fric`). Optional PCA reduction of traits for speed. |
| **6_analyze_spatial_data.R** | **Case Study 1 + spatial part of Case Study 2.** Average metrics across replicates into rasters; compute Pearson and rank correlations among richness / PD(time) / PD(trait) / FD → `tables/spatial_metric_*correlations_*.csv`; build difference maps, 95th-percentile hotspot maps, and hotspot-overlap Euler diagrams (`R/ggeulerr.R`, `R/format_for_euler.R`). Produces the PD/PDI/FRic map figures. |
| **7_species_level_prioritization.R** | For every species compute ED, MPD, NND (time & trait), plus functional uniqueness and distinctiveness, across all replicates, via `R/calculate_novelty.R`. Writes per-species Parquet to `novelty_data/output/`. |
| **8_analyze_species_prioritizations.R** | **Species part of Case Study 2.** Average and rank the species metrics; correlate functional vs. phylogenetic rankings (Pearson + Spearman, full and complete-case) → `tables/*_novelty_*correlations*.csv`, `tables/mean_*_novelty.csv`; density plots of FU vs ED and FD vs MPD; highlight species where phylogeny is a poor functional surrogate. Uses `R/get_rank_variation.R`. |
| **9_comparisons_with_molecular_phylogenies.R** | Benchmark time- and trait-scaled trees against a **true molecular** mammal tree (`phylogenies/mammal_molecular_tree.newick`) as functional surrogates, restricted to overlapping species with no imputation. Caches to `novelty_data/output/molecular_v_time_v_traits/`. |
| **10_unmeasured_characters.R** | The **simulation experiments** (Sims 1–3). Drives `R/simulate_correlation_gradient*` to test how the agreement between functional and phylogenetic metrics depends on the number of measured traits & tree depth (Sim 1), overall trait-matrix completeness (Sim 2), and clade size & crown age (Sim 3). Caches to `simulation_outputs/*.RDS`; writes the `combined_*_plot` figures. |
| **11_species_level_surrogacy.R** | Quantify how efficiently maximizing PD captures functional diversity (surrogacy, following Mazel et al. 2018) via `R/calc_species_level_surrogacy.R`. **⚠️ Work in progress** — the surrogacy-combination step currently ends in a `stop()` (see Known limitations). |

---

## `R/` helper functions

**Data preparation**
- `iucn_to_sparse.R`, `birdlife_to_sparse.R` — rasterize range maps to tidy species×cell Parquet.
- `update_avonet_names.R` — reconcile AVONET/BirdLife names to the McTavish bird taxonomy.
- `rescale_multiphylo.R` — turn a `multiPhylo` of time trees into trait-scaled trees (wraps `traittree`).

**Metric computation**
- `make_diversity_metric_rasters_fast.R` — per-cell PD/PDI/FRic (spatial metrics).
- `calculate_novelty.R` — per-species ED/MPD/NND/FU/FDist (species metrics).

**Surrogacy / greedy optimization** (adapted from Mazel et al. 2018)
- `calc_species_level_surrogacy.R` — parallel driver producing FD/PD accumulation curves and surrogacy scores.
- `random_fd_curve.R`, `maximum_fd_curve.R`, `maximum_pd_curve.R` — random and maximized accumulation curves.
- `GreedyFD_v2.R`, `GreedyMMD_v2.R` — bug-fixed greedy heuristics for max-FD and max-min phylogenetic dispersion.
- `get_aucs.R` (used) / `calc_auc.R` (older, superseded) — area-under-curve integration.
- `robust_convhulln.R` — convex-hull volume with graceful failure handling.

**Simulations**
- `simulate_correlations.R` — core engine: simulate trees + BM traits with rate heterogeneity, compute all metrics, return pairwise correlations.
- `simulate_correlation_gradient.R` — Sim 1 wrapper (over a `sigma` rate-heterogeneity gradient).
- `simulate_correlation_gradient_sampling_density.R` — Sim 2 (trait-matrix completeness).
- `simulate_correlation_gradient_phy_scale.R` — Sim 3 (clade size / age).
- `simulate_correlations_fixed_n_traits.R`, `simulate_correlations_varying_trait_coverage.R` — supporting variants.

**Plotting**
- `ggeulerr.R`, `format_for_euler.R` — area-proportional Euler diagrams of hotspot overlap.
- `get_rank_variation.R` — across-replicate variability of metrics and ranks.

---

## Data sources

| Dataset | Use | Source |
|---------|-----|--------|
| IUCN mammal range maps | Mammal distributions | IUCN Red List (2019) |
| BirdLife International range maps | Bird distributions | BirdLife International |
| Amniote Trait Database (Myhrvold et al. 2015) | Shared traits + mammal life history | Published dataset |
| AVONET (Tobias et al. 2022) | Bird morphological traits | Published dataset |
| McTavish et al. global bird phylogeny | Bird time trees | via `clootl` R package |
| `rtrees` mammal synthesis | Mammal time trees | `rtrees` R package (daijiang.r-universe.dev) |
| Mammal molecular tree | Molecular benchmark (script 9) | `phylogenies/mammal_molecular_tree.newick` |
| World Database on Protected Areas | Conservation overlap | https://www.protectedplanet.net/ (IUCN cat. I–II) |

---

## Software requirements

R (≥ 4.1 recommended, for the native `|>` pipe). Key packages:

- **Spatial/data:** `sf`, `terra`, `tidyterra`, `arrow`, `tidyverse` (`dplyr`, `readr`, `tidyr`, `ggplot2`), `readxl`
- **Phylogenetics/traits:** `ape`, `caper`, `phytools`, `PhyloMeasures`, `funrar`, `fundiversity`, `FD`, `geometry`, `traittree` (+ its dependency `Rphylopars`)
- **Trees & taxonomy:** `rtrees`, `clootl`
- **Parallel/utility:** `parallel`, `foreach`, `doParallel`, `future`, `DescTools`
- **Plotting extras:** `eulerr`, `ggforce`, `ggpubr`, `ggbump`, `colorspace`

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
3. Run the numbered scripts `1_…` → `11_…` in order. Most scripts skip work that is
   already done (they check for existing output files), so partial re-runs are cheap; pass
   `overwrite = TRUE` to force recomputation.
4. Simulation-only results (script 10) and their figures can be regenerated from cached
   `simulation_outputs/*.RDS` without the empirical data.

The pipeline is computationally heavy (100 tree replicates × global 100 km grids). Several
steps expose parallel and memory options (`future::plan`, `options(future.globals.maxSize=…)`,
`ncores`, optional PCA reduction of traits) — tune these to your machine.

## Known limitations

- **`11_species_level_surrogacy.R` is incomplete.** `R/calc_species_level_surrogacy.R`
  currently stops at the surrogacy-combination step with an explicit
  `stop("Brian: continue updating code here")`; only mammal/unique curves have been
  generated so far (`surrogacy/mammals/unique/`).
- **Manuscript vs. code scope.** The manuscript draft describes the mammal case study in
  detail; the code here has since been extended to cover **both birds and mammals**,
  multiple trait sets, a molecular-tree benchmark, and the full simulation suite.
- **Trait coverage & imputation.** Results depend on which traits are included and on
  ancestral-state / missing-data imputation (`Rphylopars`); this is examined directly in
  the simulations (script 10) and the complete-case re-analyses (scripts 8–9).

---

## Citation

If you use this code, please cite the manuscript (in prep.) and the `traittree` package.
Analysis code is released under the MIT License (© 2025 MaitnerLab).

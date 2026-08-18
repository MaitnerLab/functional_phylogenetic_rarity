# Mathematical description of the evolutionary simulations

*Companion to the simulation suite (`18_sim_incomplete_traits.R` and `18b`–`18l`), driven by
`R/simulate_incomplete_traits.R` and `R/simulate_three_way.R`.*

This note gives a formal description of the simulation experiments and situates them in
phylogenetic comparative theory. The central object is the relationship between **functional**
diversity (computed from measured traits) and **phylogenetic** diversity (computed from a
time-scaled or trait-scaled tree), and how faithfully the latter can act as a surrogate for the
former when traits are incompletely measured.

Throughout, a hat (e.g. $\hat{\cdot}$) denotes a quantity estimated from finite trait data;
unhatted symbols denote the generating process.

---

## 1. Notation

| Symbol | Meaning |
|---|---|
| $\mathcal{T}$ | phylogenetic tree with tip set $S$, $\lvert S\rvert = n$ |
| $\mathcal{E}$ | branches (edges) of $\mathcal{T}$; branch $e$ has length (time) $\ell_e$ |
| $\mathrm{pa}(u),\,\mathrm{ch}(e)$ | parent node of $u$; child node of branch $e$ |
| $T$ | mean root-to-tip depth (`n_years`) |
| $V=\mathrm{vcv}(\mathcal{T})$ | phylogenetic variance–covariance matrix; $V_{ii}$ = root-to-tip path length of tip $i$ |
| $\sigma_r$ | dispersion of the rate-of-evolution process (`sigma`) — the **rate-heterogeneity** parameter |
| $r_u$ | evolutionary rate at node $u$ (rate treated as an evolving character) |
| $\rho_e$ | per-branch evolutionary rate assigned to branch $e$ |
| $\tilde\ell_e=\rho_e^2\,\ell_e$ | **rate-scaled** branch length (expected phenotypic variance accrued on $e$) |
| $\tilde{\mathcal{T}}$ | rate-scaled ("trait-scaled") tree, branch lengths $\tilde\ell_e$ |
| $P$ | size of the full trait pool; $m\le P$ = number of *measured* traits |
| $x^{(j)}_i$ | value of trait $j$ at tip $i$ |
| $d_{ik}$ | Euclidean functional distance between tips $i,k$ over the measured traits |
| $\delta_{ik},\ \tilde\delta_{ik}$ | patristic (cophenetic) distance between $i,k$ on $\mathcal{T}$ and on $\tilde{\mathcal{T}}$ |

---

## 2. Tree generation

Each replicate draws a tree from a pure-birth (Yule) process,

$$\mathcal{T}\sim \text{Yule}(n),$$

(`phytools::pbtree(n = n_tips)`), then rescales all branch lengths to a common temporal depth
$T$:

$$\ell_e \;\longleftarrow\; \ell_e \cdot \frac{T}{\bar d}, \qquad
\bar d = \frac1n\sum_{i=1}^n V_{ii}.$$

For an ultrametric Yule tree the $V_{ii}$ are equal, so $\bar d$ is the tree height and the
rescaling simply fixes the root age at $T$. The temporal depth $T$ (`n_years`) sets the scale
over which trait divergence accumulates.

---

## 3. Rate heterogeneity: rate as an evolving character

Rather than a strict molecular/morphological clock (constant rate), the rate of trait
evolution is itself modelled as a continuous character evolving by Brownian motion (BM) along
$\mathcal{T}$. With root rate $r_0=0.1$ and dispersion $\sigma_r$,

$$r_u \mid r_{\mathrm{pa}(u)} \;\sim\; \mathcal{N}\!\big(r_{\mathrm{pa}(u)},\ \sigma_r^{2}\,\ell_{(\mathrm{pa}(u),\,u)}\big),
\qquad r_{\text{root}} = r_0,$$

yielding node-level rates $\{r_u\}$ (`rTraitCont(model="BM", ancestor=TRUE)`). Each branch is
then assigned the midpoint of its endpoint rates,

$$\boxed{\;\rho_e = \tfrac12\big(r_{\mathrm{pa}(e)} + r_{\mathrm{ch}(e)}\big).\;}$$

This is a **relaxed-clock / variable-rates BM** model in the tradition of autocorrelated-rate
relaxed clocks (Thorne, Kishino & Painter 1998; Kishino, Thorne & Bruno 2001), variable-rates
BM (O'Meara et al. 2006; Eastman et al. 2011, *auteur*; Venditti, Meade & Pagel 2011): rates
vary across the tree but are phylogenetically autocorrelated, so close relatives evolve at
similar rates. $\sigma_r=0$ recovers the strict clock (constant-rate BM); increasing $\sigma_r$
increases among-branch rate heterogeneity.

> **Modelling notes / caveats.**
> (i) Because the rate character evolves on its natural scale, $r_u$ can be negative; only
> $\rho_e^2$ enters the trait process (§4), so a negative rate acts as its absolute value. A
> strictly positive alternative is the **lognormal relaxed clock**, $\log r_u \sim \text{BM}$
> (geometric BM), examined as a robustness model.
> (ii) Two implementation bugs in the original code assigned $\rho_e = r_{\mathrm{pa}(e)}$
> (parent only, because `mean(a,b)` returns `a`) and misaligned the per-branch rate vector with
> the tree's postorder edge order inside `rTraitCont`, partially scrambling rates across
> branches. Both are corrected in the current code by building $\tilde{\mathcal T}$ directly
> (§4) and simulating with a scalar diffusion. The corrected code *strengthens* the trait-scaled
> surrogacy results relative to the buggy version (correlations higher by $\sim0.05$–$0.13$);
> no qualitative conclusion changes.

---

## 4. Trait generation: variable-rate Brownian motion

Each of $P$ traits evolves independently by BM with the branch-specific rate $\rho_e$ as its
diffusion standard deviation. The increment along branch $e$ is

$$\Delta x^{(j)}_e \sim \mathcal{N}\!\big(0,\ \rho_e^{2}\,\ell_e\big),
\qquad x^{(j)}_i = \sum_{e\,\in\,\mathrm{path}(\text{root},\,i)}\!\!\Delta x^{(j)}_e .$$

Because BM variance is additive along branches, defining the **rate-scaled branch length**
$\tilde\ell_e=\rho_e^2\ell_e$ makes each trait an ordinary BM on the rate-scaled tree
$\tilde{\mathcal T}$ with unit diffusion. The tip vector of trait $j$ is multivariate normal,

$$\mathbf{x}^{(j)} \sim \mathcal{N}\!\big(\mathbf 0,\ \Sigma\big),
\qquad
\Sigma_{ik} = \!\!\sum_{e\,\in\,\mathrm{path}(\text{root},\,\mathrm{mrca}(i,k))}\!\!\!\!\tilde\ell_e
\;=\; \mathrm{vcv}(\tilde{\mathcal T})_{ik}.$$

Thus $\tilde{\mathcal T}$ is the *theoretical target* of the trait-scaled phylogeny: a tree
whose branch lengths measure expected phenotypic divergence rather than time. (In the pipeline
$\tilde{\mathcal T}$ is not observed; it is **estimated** from the measured traits by
`traittree::scale_branches_multidimensional`, which uses `Rphylopars` for multivariate,
partially-missing ancestral-state reconstruction, giving $\hat{\tilde{\mathcal T}}$.)

The current code realises this directly and unambiguously:

```r
branch_rates_i <- (node_rates_i[edges_i[,1]] + node_rates_i[edges_i[,2]]) / 2  # rho_e
tree_rate_scaled_i$edge.length <- branch_rates_i^2 * tree_i$edge.length         # tilde ell_e
trait_j <- rTraitCont(tree_rate_scaled_i, model = "BM", sigma = 1)              # BM on tilde T
```

---

## 5. The bridge between functional and phylogenetic distance

Consider two tips $i,k$. Under the model, the difference in any single trait is Gaussian with
variance equal to the rate-scaled patristic distance:

$$x^{(j)}_i - x^{(j)}_k \sim \mathcal N\!\big(0,\ \tilde\delta_{ik}\big),
\qquad
\tilde\delta_{ik} = \Sigma_{ii}+\Sigma_{kk}-2\Sigma_{ik}
= \!\!\sum_{e\,\in\,\mathrm{path}(i,k)}\!\!\tilde\ell_e .$$

The squared Euclidean functional distance over $m$ independent measured traits is therefore a
scaled chi-square,

$$\boxed{\;d_{ik}^2 = \sum_{j=1}^{m}\big(x^{(j)}_i - x^{(j)}_k\big)^2
= \tilde\delta_{ik}\,\chi^2_m,\;}$$

so that

$$\mathbb E\big[d_{ik}^2\big] = m\,\tilde\delta_{ik},
\qquad
\mathrm{Var}\big(d_{ik}^2\big) = 2m\,\tilde\delta_{ik}^2,
\qquad
\frac{\mathrm{sd}(d_{ik}^2)}{\mathbb E[d_{ik}^2]} = \sqrt{\tfrac{2}{m}} .$$

*(Verified numerically: regressing the Monte-Carlo $\mathbb E[d_{ik}^2]$ on $\tilde\delta_{ik}$
gives $r=0.999$, slope $\approx 1.0$.)*

This single identity organizes the whole study:

1. **Trait-scaled PD is the *correct* phylogenetic surrogate for functional distance.**
   Pairwise squared functional distance is an unbiased estimator of the patristic distance on
   the rate-scaled tree, $d_{ik}^2/m \to \tilde\delta_{ik}$. Hence metrics built on
   $\tilde{\mathcal T}$ (trait-scaled ED, MPD, NND) target the same quantity as functional
   rarity metrics.

2. **Finite trait sampling is $\chi^2_m$ noise that shrinks as $1/\sqrt m$.** The estimator's
   coefficient of variation is $\sqrt{2/m}$, so the correlation between sampled functional
   distance and $\tilde\delta$ increases monotonically toward 1 as the number of measured
   traits $m$ grows. This is the **fraction-of-traits-measured** axis of the phase diagram (§7).

3. **Time-scaled PD is correct only under a clock.** Time-based metrics use $\delta_{ik}$
   (branch lengths $\ell_e$) in place of $\tilde\delta_{ik}$ (branch lengths $\rho_e^2\ell_e$).
   Since $\tilde\ell_e=\rho_e^2\ell_e$, time and phenotype coincide (up to a constant) **iff**
   $\rho_e$ is constant across branches, i.e. $\sigma_r=0$. Rate heterogeneity $\sigma_r>0$
   drives a wedge between $\delta$ and $\tilde\delta$, degrading time-scaled surrogacy while
   leaving trait-scaled surrogacy (asymptotically) intact. This is the **rate-heterogeneity**
   axis of the phase diagram (§7).

4. **Concavity explains why correlations are high but below 1 even for large $m$.** Functional
   *distinctiveness* aggregates $d_{ik}\approx\sqrt{m\,\tilde\delta_{ik}}$ (not $d_{ik}^2$), a
   concave, monotone transform of $\tilde\delta$; so functional and trait-scaled phylogenetic
   distinctiveness are strongly but imperfectly correlated by construction.

---

## 6. Rarity / distinctiveness metrics

For each replicate and each measured-trait subset, the following per-species quantities are
computed and cross-correlated. Let $d_{ik}$ be functional (Euclidean, over measured traits)
and $\delta^{\bullet}_{ik}$ patristic on tree $\bullet\in\{\text{time }\mathcal T,\ \text{trait }\hat{\tilde{\mathcal T}}\}$.

**Functional (trait-space):**

$$\text{Functional uniqueness}\quad U_i=\min_{k\ne i} d_{ik}
\qquad\text{(nearest neighbour; \texttt{funrar::uniqueness})}$$

$$\text{Functional distinctiveness}\quad D_i=\frac1{n-1}\sum_{k\ne i} d_{ik}
\qquad\text{(global mean; \texttt{funrar::distinctiveness\_global})}$$

**Phylogenetic (on either tree):**

$$\text{Evolutionary distinctiveness (fair proportion)}\quad
\mathrm{ED}_i=\!\!\sum_{e\,\in\,\mathrm{path}(\text{root},\,i)}\!\!\frac{\ell_e^{\bullet}}{n_e},
\quad n_e=\#\{\text{tips descending from }e\}$$

$$\mathrm{MPD}_i=\frac1{n-1}\sum_{k\ne i}\delta^{\bullet}_{ik},
\qquad
\mathrm{NND}_i=\min_{k\ne i}\delta^{\bullet}_{ik}.$$

These per-species metrics give the *pairwise-distance* view of surrogacy, each computed on both
the **time** tree ($\ell_e$) and the **trait-scaled** tree ($\hat{\tilde\ell}_e$). The current
simulation suite scores surrogacy at the *set* level instead (§7): three tools each greedily
accumulate species — maximizing Faith's PD on $\mathcal T$ (time-scaled PD), PD on
$\hat{\tilde{\mathcal T}}$ (trait-scaled PD), or measured-trait functional richness (direct FD) —
and each order is scored by the area under its functional-accumulation curve in the **full**
$P$-trait space. Greedily maximizing PD on $\hat{\tilde{\mathcal T}}$ maximizes coverage of
expected functional distance (§5), so trait-scaled PD targets full-space FD; time-scaled PD does
so only under a clock ($\sigma_r = 0$); and measured-trait FD is a $\chi^2_m$-noisy view of the
same space that sharpens as $m\to P$.

---

## 7. The experiments

The **main experiment** (`18c`–`18e`; figure via `R/build_fig_sim_phase_continuous.R`) sweeps
the two theoretical axes of §5 and records, at each point, which of the three tools has the
highest full-space AUC — the *preferred tool*:

| Axis | Quantity | §5 mechanism |
|---|---|---|
| rate heterogeneity | realized CV of the among-branch rates $\rho_e$ (set by $\sigma_r$) | the time-vs-trait wedge (§5.3) |
| fraction of traits measured | $m/P$ | the $\chi^2_m$ sampling-noise axis (§5.2) |

The result is a **phase diagram** (main-text Fig. 2): trait-scaled PD is preferred across most
of the plane, time-scaled PD only near the clock limit (low rate CV), and direct FD only when
traits are richly measured.

**Robustness variants** re-run the same machinery, changing one ingredient at a time
(Supplementary Figs. S1–S7):

| Script | Variant | Change |
|---|---|---|
| `18f` | evolutionary model | traits under OU, Early-Burst/ACDC, two-rate (Brownie), a lognormal relaxed clock, or rate-as-a-trait BM instead of the baseline variable-rate BM (§9) |
| `18h` | among-trait rate correlation | rates shared across traits ($\rho\!\to\!1$) vs. independent per-trait rates ($\rho\!\to\!0$) |
| `18i` | trait-pool size | $P$ from 8 to 128 |
| `18j` | tree-generating model | Yule, birth–death, high-turnover, coalescent |
| `18l` | PCA reduction | scoring FD on 2–6 principal axes, and with no PCA |
| `18g` | area-level (spatial) | selection units are grid cells over simulated ranges (phylo-structured centroids, following Rangel et al. 2007) rather than species, with a strict species-richness comparator added |
| `18k` | Tucker convergence | phylogenetic vs. functional dispersion (MPD) as a function of trait count |

All drivers are deterministic and resumable, writing raw rows to `tables/sim_three_way_*_raw.csv`.

---

## 8. Broader context

* **Does phylogeny capture function?** The study operationalises the long-running question of
  whether phylogenetic diversity is an adequate surrogate for functional diversity
  (Faith 1992; Tucker et al. 2017; Mazel et al. 2018, who show PD can capture FD poorly). The
  identity in §5 gives the mechanism: under (variable-rate) BM, phylogenetic distance on the
  *rate-scaled* tree **is** expected functional distance; mismatch arises only from (a) using
  the time tree under rate heterogeneity, and (b) finite/incomplete trait sampling.

* **Phylogenetic signal.** $\sigma_r$ modulates how tightly trait divergence tracks time, i.e.
  the strength and homogeneity of phylogenetic signal (Blomberg, Garland & Ives 2003;
  Pagel's $\lambda$). The strict-clock case $\sigma_r=0$ is maximal, homogeneous signal;
  $\sigma_r>0$ is heterogeneous signal.

* **Relaxed clocks / variable rates.** The rate-as-a-trait construction is an autocorrelated
  relaxed clock (Thorne et al. 1998; Kishino et al. 2001) and a continuous analogue of
  variable-rate BM models (O'Meara et al. 2006; Eastman et al. 2011; Venditti et al. 2011).
  Robustness models (§3 caveat) — a lognormal relaxed clock, Ornstein–Uhlenbeck
  (Hansen 1997; Butler & King 2004), and Early-Burst/ACDC (Blomberg et al. 2003; Harmon
  et al. 2010) — test whether the surrogacy conclusions survive departures from variable-rate
  BM.

* **Trait- vs time-scaled trees.** Re-scaling branch lengths to inferred phenotypic change
  (here via `traittree`/`Rphylopars`) rather than time is the constructive counterpart to the
  §5 identity, and connects to morphological branch-length and rate-estimation literatures
  (e.g. the estimation of $\tilde\ell_e$ under multivariate BM).

---

## 9. Robustness across evolutionary models

The baseline generates traits under variable-rate BM. `18f_sim_three_way_models.R` re-runs the
full three-way comparison with the trait-generating process swapped for alternatives — a
lognormal relaxed clock, single-optimum Ornstein–Uhlenbeck (`mvMORPH`), Early-Burst/ACDC, a
two-rate (Brownie) process, and rate-as-a-trait BM — each swept from its clock/BM limit to a
strong non-clock setting (Supplementary Fig. S1). The qualitative findings:

1. **Clock-limit sanity check.** At the clock limit all models coincide, confirming the
   generators agree.
2. **The core result generalizes.** Trait-scaled surrogacy ≥ time-scaled in every model at every
   strength — the central claim is not an artifact of the variable-rate BM model.
3. **Where trait-scaling matters most.** When rate heterogeneity is *uncorrelated with time*
   (variable-rate BM, lognormal), trait-scaled surrogacy stays high while time-scaled collapses —
   exactly the regime the $\mathbb E[d^2]=m\,\tilde\delta$ identity targets.
4. **OU erodes all signal.** Strong stabilizing selection saturates trait divergence, so *both*
   surrogates fall; trait-scaled stays relatively better, but absolute surrogacy is limited.
5. **EB is the exception.** Early bursts concentrate divergence deep in the tree, where the time
   tree has resolution, so time-scaled surrogacy is adequate — even preferable — under EB-like
   dynamics.

**Practical takeaway.** Trait-scaling is the safer default across evolutionary scenarios, and its
advantage is largest precisely when time-scaling fails (time-uncorrelated rate heterogeneity).
The main caveats are OU (little signal to recover) and EB (time-scaling already works). These are
robustness supplements to the primary BM results, not replacements.

## One-paragraph summary

A Yule tree is scaled to depth $T$; evolutionary rate is an autocorrelated BM character with
dispersion $\sigma_r$, giving branch rates $\rho_e$ and a rate-scaled tree
$\tilde{\mathcal T}$ with branch lengths $\tilde\ell_e=\rho_e^2\ell_e$. Traits are BM on
$\tilde{\mathcal T}$, so squared functional distance satisfies
$d_{ik}^2=\tilde\delta_{ik}\,\chi^2_m$: trait-scaled phylogenetic distance is expected
functional distance, sampled functional distance converges to it at rate $1/\sqrt m$, and
time-scaled distance is correct only when $\sigma_r=0$. The experiments manipulate rate
heterogeneity and the fraction of traits measured (the main phase diagram, Fig. 2) and check
robustness to the evolutionary model, among-trait rate correlation, trait-pool size,
tree-generating model, PCA reduction, a spatial (area-level) formulation, and trait-count
convergence — mapping where phylogeny is an adequate surrogate for function.

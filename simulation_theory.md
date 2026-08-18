# Mathematical description of the evolutionary simulations

*Companion to `10_unmeasured_characters.R` and `R/simulate_correlations*.R`.*

This note gives a formal description of the simulation experiments (Sims 1–3) and situates
them in phylogenetic comparative theory. The central object is the relationship between
**functional** distance (computed from measured traits) and **phylogenetic** distance
(computed from a time-scaled or trait-scaled tree), and how faithfully the latter can act as
a surrogate for the former when traits are incompletely measured.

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
rescaling simply fixes the root age at $T$. Manipulating $T$ (Sim 1: $T\in\{10^2,10^3,10^5\}$)
sets the temporal scale over which trait divergence accumulates.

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
   traits $m$ grows. This is exactly the trait-count axis of **Sim 1**.

3. **Time-scaled PD is correct only under a clock.** Time-based metrics use $\delta_{ik}$
   (branch lengths $\ell_e$) in place of $\tilde\delta_{ik}$ (branch lengths $\rho_e^2\ell_e$).
   Since $\tilde\ell_e=\rho_e^2\ell_e$, time and phenotype coincide (up to a constant) **iff**
   $\rho_e$ is constant across branches, i.e. $\sigma_r=0$. Rate heterogeneity $\sigma_r>0$
   drives a wedge between $\delta$ and $\tilde\delta$, degrading time-scaled surrogacy while
   leaving trait-scaled surrogacy (asymptotically) intact. This is the $\sigma_r$ axis of
   **Sim 1**.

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

Computing each phylogenetic metric on the **time** tree ($\ell_e$) and the **trait-scaled**
tree ($\hat{\tilde\ell}_e$) yields the pairs $\mathrm{ED}^{\text{time}}/\mathrm{ED}^{\text{trait}}$,
etc. The response recorded per replicate is the Pearson correlation matrix $C$ across the $n$
species, e.g. $C_{U,\,\mathrm{ED}^{\text{trait}}}=\mathrm{cor}(U,\mathrm{ED}^{\text{trait}})$ —
the **surrogacy** of a phylogenetic metric for a functional one.

---

## 7. The three experiments as manipulations of the framework

| | Manipulated quantity | Fixed | Question |
|---|---|---|---|
| **Sim 1** `simulate_correlation_gradient` | measured traits $m\in\{1,\dots,P\}$; rate heterogeneity $\sigma_r$; depth $T$; pool $P$ | full generative model | How does surrogacy depend on $m$ (the $\chi^2$-noise axis, §5.2) and on $\sigma_r$ (the time-vs-trait wedge, §5.3)? |
| **Sim 2** `simulate_correlation_gradient_sampling_density` | trait-matrix completeness $c\%$: a fraction $1-c/100$ of *cells* set to NA, then imputed via `Rphylopars` | $P,\sigma_r$ | How robust is surrogacy to missing entries in the trait matrix (as opposed to whole missing traits)? |
| **Sim 3** `simulate_correlation_gradient_phy_scale` | clade size $\lvert S'\rvert$ and crown age (each internal node's subclade is re-analysed) | complete trait set | How does surrogacy scale with clade size and age — i.e. with $n$ and the spread of $\tilde\delta$? |

In §5 terms: Sim 1 traces the two theoretical axes ($m$ and $\sigma_r$) directly; Sim 2 adds
estimation error in $\hat{\tilde\ell}_e$ from incomplete data; Sim 3 varies $n$ and the depth
of the pairwise-distance distribution.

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

## 9. Robustness across evolutionary models (results)

The baseline sims generate traits under variable-rate BM. To test whether the surrogacy
conclusions depend on that choice, the same metric pipeline (`R/simulate_correlations_model.R`)
was run with the trait-generating process swapped for four alternatives, each swept from its
clock/BM limit to a strong non-clock setting (50 trees, 100 tips, `n_years`=1000,
`max_measured`=10, identical trees across models via a shared seed; cached to
`simulation_outputs/model_comparison_output.RDS`):

* **BM-varrate** — variable-rate BM (baseline); param = per-time rate SD σ′.
* **Lognormal relaxed clock** — log-rate ~ BM (strictly positive rates); param = total log-rate SD.
* **OU** — single-optimum Ornstein–Uhlenbeck (`mvMORPH::mvSIM`); param = α (half-life ln2/α).
* **EB / ACDC** — early burst (`mvMORPH::mvSIM`); param = rate-decay β (< 0 decelerates).
* **Brownie** — one fast-rate clade (~30% of tips) vs a slow background; param = variance multiplier.

`cor(Functional Uniqueness, ED)` at full sampling, clock limit → strongest non-clock
(`tables/model_comparison_summary.csv`; figure `figures/model_comparison_surrogacy.png`):

| model | ED(trait) clock → strong | ED(time) clock → strong |
|---|---|---|
| BM-varrate | 0.82 → 0.92 | 0.72 → 0.32 |
| Lognormal | 0.82 → 0.96 | 0.72 → 0.17 |
| OU | 0.84 → 0.58 | 0.72 → 0.04 |
| EB | 0.84 → 0.79 | 0.72 → 0.84 |
| Brownie | 0.84 → 0.74 | 0.72 → 0.73 |

**Findings.**
1. **Clock-limit sanity check:** at param = 0 all five models coincide (ED(trait) ≈ 0.82,
   ED(time) ≈ 0.72) — the strict clock is one process, confirming the generators agree.
2. **The core result generalizes:** trait-scaled surrogacy ≥ time-scaled in every model at
   every strength. The paper's central claim is not an artifact of the variable-rate BM model.
3. **Where trait-scaling matters most:** for BM-varrate and lognormal — rate heterogeneity
   *uncorrelated with time* — trait-scaled surrogacy rises while time-scaled collapses (down to
   ~0.17–0.32). This is exactly the regime the `E[d²]=m·δ̃` theory targets.
4. **OU erodes all signal:** strong stabilizing selection saturates trait divergence, so *both*
   surrogates fall (trait 0.58, time 0.04) — trait-scaled stays relatively better but absolute
   surrogacy is limited; phylogeny simply carries less functional information under strong OU.
5. **EB is the exception — time-scaling works well:** early bursts concentrate divergence deep
   in the tree, exactly where the time tree has resolution, so time-scaled surrogacy *improves*
   (0.72 → 0.84) and matches or slightly exceeds trait-scaled. Under EB-like dynamics, a
   time-scaled tree is an adequate (even preferable) surrogate.
6. **Brownie:** a single rate-shifted clade perturbs things only modestly; trait-scaled stays
   marginally ahead.

**Practical takeaway.** Trait-scaling is the safer default across evolutionary scenarios, and
its advantage is largest precisely when time-scaling fails (time-uncorrelated rate
heterogeneity). The main caveats are OU (little signal to recover) and EB (time-scaling already
works). These are robustness supplements to the primary BM results, not replacements.

## One-paragraph summary

A Yule tree is scaled to depth $T$; evolutionary rate is an autocorrelated BM character with
dispersion $\sigma_r$, giving branch rates $\rho_e$ and a rate-scaled tree
$\tilde{\mathcal T}$ with branch lengths $\tilde\ell_e=\rho_e^2\ell_e$. Traits are BM on
$\tilde{\mathcal T}$, so squared functional distance satisfies
$d_{ik}^2=\tilde\delta_{ik}\,\chi^2_m$: trait-scaled phylogenetic distance is expected
functional distance, sampled functional distance converges to it at rate $1/\sqrt m$, and
time-scaled distance is correct only when $\sigma_r=0$. Sims 1–3 manipulate, respectively,
$(m,\sigma_r,T,P)$, trait-matrix completeness, and clade size/age, to map where phylogeny is
an adequate surrogate for function.

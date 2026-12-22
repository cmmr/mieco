# `stochasticity_ratio()`: normalized and modified stochasticity ratios (NST, MST)

**Priority:** 110. **Tier:** **clean room**. NST 3.1.10 (CRAN, `License:
GPL-2`, checked 2026-12-03) is output-only; work from Ning et al. (2019,
*PNAS*, open access, with its SI Appendix), Dini-Andreote et al. (2015)
and Liang et al. (2020) for MST, NST's Rd pages, and outputs. Read
[README.md](README.md) and [assembly_processes.md](assembly_processes.md)
first: this item reuses `raup_crick_bray()`'s null-community draws
(`raup_crick_core()`, `src/` null code) and its threading.


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- No open questions. Built as planned.


## Decisions made while implementing (2026-12-21)

Sources: the paper's main text (Eqs. 1-15, from PMC; the SI PDF could not
be downloaded), NST 3.1.10's help pages (tNST, cNST, nst.boot, taxo.null,
null.models), and NST's outputs. NST's R code was not read.

- **Formulas** (the ✱s): xi(x, y) = (x - y)/x for x > y, (y - x)/(1 - x)
  for x < y, and 0 for x = y (NST gives a pair with C = E an ST and MST of
  1). ST = mean of 1 - xi(C, E) over the group's pairs; NST by Eq. 13 with
  C^D = 1 when C >= E, and m = min over the draws of the group's sum of
  xi(E^(k), E); MST = mean over pairs of 1 - xi(C, E) / xi(C^D, E), 1 when
  C = E. Settled on cNST() given random observed and null dissimilarities,
  including the special cases C = E = 0 and C = E = 1: all agree to 1e-16.
  NST is not clamped (it can leave 0 .. 1 slightly); when its denominator
  is 0 it is NA.
- **Null tables:** drawn from the whole table (NST's `meta.group = NULL`),
  one table per draw serving every pair. Abundances: one individual per
  present feature, the rest multinomially with probabilities proportional
  to the features' column totals (NST's "region": checked on taxo.null()
  outputs; this differs from raup_crick_bray()'s mean relative abundances,
  so the shared null code of raup_crick_core() was not reused; the
  presence-absence models of src/null_models.c were). 'pf' = r1; 'pe' = a
  new model BNULL_PE (F cells drawn one at a time in proportion to their
  column's count, as `sample(prob =)` over the n x D cells: matched NST's
  occupancy means from 4,000 tables); 'ff' = quasiswap, each table drawn
  independently. NST's FF uses one swap chain whose k-th table is k swap
  rounds from the observed table (taxo.null(burnin = k) outputs), which
  biases its first tables toward the observed one: documented as a
  difference, not copied. Only 'pf', 'pe', 'ff' are offered (the plan's
  recommendation).
- **Similarities:** 'jaccard' = Ruzicka with abundances, Jaccard without;
  'bray' = 1 - Bray-Curtis, Sorensen without; on raw counts (checked: tNST's
  D.ij is vegdist() of the raw table). Two empty null communities ('pe'
  only) count as identical; abundances require whole numbers; observed
  empty samples are an error.
- **Bootstrap** (the ✱ on nst.boot()), settled on its outputs by exact
  enumeration of small groups: a group's q samples drawn with replacement,
  redrawn until two differ; every pair of drawn positions holding two
  different samples counts once (weight a*b for samples drawn a and b
  times); C and E fixed, m recomputed from the same draws. The observed
  value is the first of n + 1 values used for summaries and p-values (as
  NST). p-value: the share of all value pairs whose difference is 0 or
  against the observed sign (NST's one-tailed p.count), doubled and capped
  at 1 (NST's two.tail = TRUE); 1 when the observed difference is 0.
  Wilcoxon tests and nst.panova() left out.
- **Names:** `n_bootstraps` (not the plan's `n_boot`: the glossary's
  existing name and the n_<unit> rule); `compare` as in distance_decay(),
  default TRUE (NST's docs say to use the bootstrap for NST's variation).
  `n_draws` default 1000 (NST's `rand`); `n_bootstraps` 999 (nst.boot's).
  Limits: `n_draws` 1 .. 1e5 and `n_bootstraps` 1 .. 1e5, low enough that
  tests/full/{build,validation}/test-mieco_schema.r's call at each maximum stays quick (at
  1e7 bootstraps the probe ran out of memory and killed the suite).
- **Result:** kind `stochasticity_ratio`, one row per group (group,
  n_samples, n_pairs, st, nst, mst); parts `pairs`, `bootstrap`,
  `comparisons`; attribute `bootstrap_values` for the box plot. Plots:
  plot_bar() (index nst/mst/st, line at 0.5) and plot_box() of the
  bootstrap values with the adjusted p-values as brackets (alpha_plot_box()
  gained `points = FALSE` so thousands of values aren't drawn as dots).
- **Speed:** draws in parallel rounds of at most 4M pair values; Ebar needs
  all draws before m, so when the draws don't fit one round they are drawn
  twice (identical results; tested with a forced small round). The
  bootstrap costs a weighted sum over each resample's pairs per draw.
- **Fixture:** a synthetic 12 x 40 table (NST's own `tda` data was not
  committed); NST's null tables and outputs are committed under
  tests/full/expected/ (output-only use).


## What it is

Ning et al. (2019) estimate how **stochastic** the assembly of a group of
communities is, as one number per group, from how far the observed
between-sample similarities \eqn{C_{ij}} are from their null expectations
\eqn{\bar E_{ij}} (means over null communities that keep chosen
properties of the table: the "PF" null by default, taxa drawn with
probability proportional to their occurrence frequency, sample richness
fixed; ✱ and the abundance-weighted variant):

- **Stochasticity ratio** ST: under deterministic selection that makes
  communities more similar than chance, \eqn{\bar C > \bar E} and
  \eqn{ST = \sum \bar E_{ij} / \sum C_{ij}}; when selection makes them
  less similar, the ratio is taken on the dissimilarity side. ✱ The exact
  case split (per pair or per group) and the formula on the dissimilarity
  side must be taken from the paper's Methods and SI, equation by
  equation.
- **NST** rescales ST to 0..1 against its value under complete
  determinism (✱ \eqn{NST = (ST - ST_{min}) / (1 - ST_{min})}, with
  \eqn{ST_{min}} as defined in the paper); 50% is the boundary papers use
  between "more deterministic" and "more stochastic".
- **MST** (modified stochasticity ratio; Liang et al. 2020, after
  Dini-Andreote et al. 2015's \eqn{\beta}-deviation logic) corrects a bias
  of NST when the null and observed similarities are close; NST's
  `tNST()` reports both. ✱ formula from Liang et al. and NST's Rd.
- Group comparisons: NST's `nst.boot()` bootstraps samples within groups
  to give each group's NST distribution and pairwise p-values, and
  `nst.panova()` runs a permutational ANOVA on the pairwise ST values.
  Papers report NST (or MST) per treatment with the bootstrap
  comparison.

The workflow review found iCAMP and NST together (484 mentions) now about
as common as whole-community betaNTI in environmental Methods, and NST in
4 of 20 sampled pipelines; mieco has the betaNTI / RC_bray framework but
neither ratio.

**Demand** (retrieved 2026-12-03). OpenAlex citations 2022-26 of Ning et
al. (2019, W2966514282): **1,179**, rising (141, 182, 232, 268, 356 a
year). Europe PMC microbiome full-text mentions 2022-26 (queries end `AND
(microbiome OR microbiota) AND PUB_YEAR:[2022 TO 2026]`):
`("normalized stochasticity ratio" OR "modified stochasticity ratio")`
265; `("stochasticity ratio")` **277**. **Demand 3.** **Effort 3**
(clean room, several null models, and a bootstrap comparison; the null
draws exist). **D - E = 0.**


## Names

- `stochasticity_ratio()`: rule 4 (spell out: `nst` is cryptic and
  collides with nothing but would be unreadable); the docs name NST, MST,
  tNST and the NST package.
- Arguments: `counts`, `groups`, `data`, `metric` (new here; the
  similarity: `'jaccard'` (NST's default) or `'bray'`; ✱ NST offers more,
  plan these two first), `null_model` (new: NST's `null.model` codes,
  lowercase: `'pf'` default; ✱ which of NST's nine (EE, EP, EF, PE, PP,
  PF, FE, FP, FF) to support: recommend `'pf'`, `'ff'` and `'pe'` first),
  `abundance_weighted` (new; NST's `abundance.weighted`), `n_draws`,
  `n_boot` / `compare` (phase 2), `seed`, `cpus`.
- The phylogenetic version (`pNST()`, on betaMNTD / betaMPD nulls) is
  **not** planned here: it needs `beta_mntd()`'s null machinery and a
  separate statement of its formula; a later phase if asked.


## Design

### Signature

```r
stochasticity_ratio(counts, groups = NULL, data = NULL, metric = 'jaccard',
                    null_model = 'pf', abundance_weighted = TRUE,
                    n_draws = 1000L, margin = 1L, seed = 0L,
                    cpus = n_cpus())
```

### Algorithm

1. Observed \eqn{C_{ij}} for every within-group pair (similarity: \eqn{1 -}
   Jaccard or \eqn{1 -} Bray-Curtis, ✱ or NST's own definitions, e.g.
   abundance-weighted Jaccard = Ruzicka).
2. `n_draws` null tables under `null_model`, within each group (✱ or over
   the whole table: NST's `group` vs `meta.group` arguments; follow its
   default), each sample's null community drawn once per draw and used for
   all its pairs (as `raup_crick_null()` does; ✱ check NST does the same
   from its outputs' correlation, as was done for iCAMP). Draws in
   parallel, one PCG stream per sample and draw.
3. \eqn{\bar E_{ij}} and the per-pair and per-group ST, NST, MST by the
   paper's formulas.

The PF null with abundances matches iCAMP's RC null that
`raup_crick_null()` draws (✱ confirm from NST's Rd: "PF" with
`abundance.weighted = TRUE`); the others are new fixed/equiprobable
variants of the same sampler (the swap-based fixed-fixed null exists in
`src/null_models.c` for `nodf_test()` and `niche_breadth_test()`).

### Result

A data frame of kind `stochasticity_ratio`: one row per group, `group`,
`st`, `nst`, `mst`, `n_samples`, with attributes `metric`, `null_model`,
`abundance_weighted`, `n_draws`, and `pairs` (a data frame of the per-pair
\eqn{C}, \eqn{\bar E}, ST). `plot()`: bars of NST (or MST) per group with
the 50% line, and, with phase 2, the bootstrap distributions as box plots
(as NST papers show them).

### Phase 2: group comparison

`compare = TRUE`, `n_boot = 1000`: NST's `nst.boot()` (✱ resampling unit
and p-value from its Rd and outputs), with `p_adjust = 'holm'` across
pairs of groups (README's pairwise rule). `nst.panova()` only if asked.


## Reference implementations

- NST 3.1.10 `tNST(comm, group, dist.method = 'jaccard', null.model =
  'PF', abundance.weighted = TRUE, rand = 1000, nworker = 1)` and
  `nst.boot()` (output-only), `data-raw/expected/stochasticity_ratio.r`, on
  a rarefied subset of `ex_counts` with two groups built to differ in
  determinism.
- Deterministic checks: given the same null tables (export NST's
  randomized communities if its functions allow it; otherwise build a
  null table set in R and run both formula implementations), ST, NST, MST
  match at 1e-10. Statistical checks: with 9,999 draws, each group's NST
  within Monte Carlo error of NST's.


## Tests

- Fixtures; a group of 2 samples; identical samples (\eqn{C = 1});
  samples with no shared taxa; a single group; every supported null
  model (row and column sums kept as the model says); `abundance_weighted
  = FALSE`.
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

Medium: the formulas are short but must be pinned down exactly; two or
three null models; the bootstrap comparison.


## References

- Ning, D., Deng, Y., Tiedje, J. M., & Zhou, J. (2019). A general
  framework for quantitatively assessing ecological stochasticity. *PNAS*,
  116, 16892-16898.
- Dini-Andreote, F., Stegen, J. C., van Elsas, J. D., & Salles, J. F.
  (2015). Disentangling mechanisms that mediate the balance between
  stochastic and deterministic processes in microbial succession. *PNAS*,
  112, E1326-E1332.
- Liang, Y., Ning, D., Lu, Z., et al. (2020). Century long fertilization
  reduces stochasticity controlling grassland microbial community
  succession. *Soil Biology and Biochemistry*, 151, 108023.
- Zhou, J., & Ning, D. (2017). Stochastic community assembly: does it
  matter in microbial ecology? *Microbiology and Molecular Biology
  Reviews*, 81, e00002-17.

# `titan()`: Threshold Indicator Taxa ANalysis

**Priority:** 125. **Tier:** **clean room**. The reference, CRAN
**TITAN2 2.4.4** (`titan()`), is **GPL-2**: its `DESCRIPTION` says
`License: GPL-2` (read 2026-12-15, the first thing checked, from the
package installed into `/opt/rlib-titan`). So it is **output-only**: work
from the papers (Baker & King 2010; King & Baker 2010; Baker & King 2013;
Dufrêne & Legendre 1997), TITAN2's **documentation** (its Rd pages and the
vignette "An Introduction to TITAN2", both read 2026-12-15) and its
**outputs** (the exported `titan()` and `getivz()`, and the internal
`env.part()` called as a black box). Never print a TITAN2 function's body
or open its `R/` directory; never copy its data (`glades.taxa`,
`glades.env`, `glades.titan` are GPL package data) into mieco's tests.
No permissive implementation exists (PyPI has none; the original 2010
script, Appendix 3 of Baker & King 2010, is the same authors' code that
became TITAN2). Read [README.md](README.md) first, then
[indicator_species.md](indicator_species.md), whose IndVal this reuses.


## What it is

TITAN (Baker & King 2010) finds where along an environmental gradient
(phosphorus, urbanization, a hormone level) each taxon changes, and where
many change together. Samples are sorted by the gradient; every split of
them into a left and a right group (each of at least `min_split`
samples) is a candidate change point. For each taxon and split, the
two-group indicator value (IndVal, Dufrêne & Legendre 1997) is computed for
each side; the larger, and its side (left: a **decreaser**, z-; right: an
**increaser**, z+), are kept. Because IndVal depends on the groups' sizes,
it is standardized by permutation into a z score, (IndVal - mean of
permuted IndVals) / their sd, the permutations reassigning the samples to
groups of the same sizes. A taxon's change point is the split of its
largest z (or, optionally, its largest IndVal). Summing the z scores of
the taxa that are decreasers (increasers) at each split gives sum(z-)
(sum(z+)), whose peaks are community change points. Bootstrap resamples of
the samples, each analysed in full with its own permutations, give each
taxon's **purity** (the share of resamples whose direction agrees with the
observed one), **reliability** (the share whose permutation p-value at
their change point is at most 0.05), quantiles of its change point, and
quantiles of the community change points; taxa both pure and reliable
(0.95 each by default) are the indicator taxa, and their z scores make
filtered sum(z) curves.

**Why now.** Keady et al. (2021), the paper behind
`vignettes/articles/case_animal_elephants.Rmd`, ran TITAN of the African
elephants' ASVs along prolactin; the article could not reproduce it
("Mixed models, TITAN: not attempted: not in mieco"). TITAN is used for
environmental thresholds of microbial communities (soil, streams,
wastewater) and host gradients.

**Demand** (retrieved 2026-12-15). OpenAlex: Baker & King (2010) 384
citations 2022–26 (59, 61, 61, 92, 111: rising); Baker & King (2013) 42.
Europe PMC full text 2022–26, `("threshold indicator taxa" OR TITAN2)`:
156, of which 36 with `AND (microbiome OR microbiota)`. **Demand 2**
(a few hundred citations). **Effort 4** (clean room; heavy permutation
times bootstrap computation; three conventions pinned from outputs).
**D − E = −2.** Ranked last among open items by the score; added as item
125 because a case study needs it.


## Names

- **`titan()`**: the method's published acronym, as TITAN2 names it (rule
  1). Not a name in any base R package (checked: base, compiler, datasets,
  grDevices, graphics, grid, methods, parallel, splines, stats, stats4,
  tcltk, tools, utils). "Same names in other packages": `TITAN2::titan()`,
  which it masks when both are attached.
- **A plain function**, joining no wrapper: it returns a feature table of
  change points, not a test of groups (`da_test()` wants groups or a
  model), and its arguments are its own.
- **Arguments** (TITAN2's name → mieco's):

  | TITAN2 | mieco | Why |
  |:-------|:------|:----|
  | `txa` | `counts` (first, with `margin`) | every count-table method |
  | `env` | `gradient` (+ `data`) | One value per sample, or a column of `data` (`per_sample()`'s rule, as `groups`). `env` reads as an R environment. `gradient` is also `tsne()`'s (exact or Barnes-Hut): a second meaning, kept on purpose as `type` and `index` are, since the two never meet in one function. **Ask** the user (alternatives: `x`, `env`). |
  | `minSplt = 5` | `min_split = 5L` | `min_<unit>`: the fewest samples on either side of a split |
  | `numPerm = 250` | `permutations = 250L` | the shared name; 250, TITAN2's default, not mieco's usual 999 (README §7 allows a reference's smaller default where cost demands: permutations run inside every bootstrap). A matrix of permutations is accepted, as elsewhere. |
  | `boot`, `nBoot = 500` | `n_bootstraps = 500L` | `0` is `boot = FALSE` |
  | `imax = FALSE` | `change_point = c('z', 'indval')` | a choice reads better than a flag; `'z'` is `imax = FALSE` |
  | `ivTot = FALSE` | `index = c('indval_g', 'indval')` | the same two IndVals as `indicator_species(index =)`: TITAN2's default (mean relative abundance) is the group-equalized IndVal.g; `ivTot = TRUE` (total relative abundance) is the non-equalized IndVal |
  | `pur.cut`, `rel.cut` (0.95) | `min_purity`, `min_reliability` (0.95) | inclusive lower bounds (`min_`) |
  | (fixed 0.05) | `alpha = 0.05` | reliability's p-value cutoff, fixed in TITAN2 |
  | `ncpus`, `memory`, `messaging` | `cpus` (last) | memory is never an issue (below) |
  | (R's RNG) | `seed = 0L` | PCG |

  So: `titan(counts, gradient, data = NULL, margin = 1L, min_split = 5L,
  permutations = 250L, n_bootstraps = 500L, change_point = c('z',
  'indval'), index = c('indval_g', 'indval'), alpha = 0.05, min_purity =
  0.95, min_reliability = 0.95, seed = 0L, cpus = n_cpus())`.
- Values are used as given (no `norm`), as `indicator_species()`: the docs
  say to give relative abundances when depths differ (TITAN2's vignette
  uses log densities; Keady et al. used proportions).


## Algorithm, with TITAN2's conventions (✱ = pinned from outputs, below)

n samples, sorted by the gradient. **Splits** are the positions g =
`min_split`, ..., n − `min_split` (group 1 = the first g samples): **n −
2 `min_split` + 1** of them ✱ (`env.part()`'s documentation says n − 2
`minSplt`; its output has one more). **Tied gradient values** are put in a
**random order** ✱ and split like any others (TITAN2 draws the order with
R's RNG at every call: two seeds give different splits among the tied
samples), so splits between tied samples exist and a taxon's IndVal there
depends on the draw. mieco does the same with PCG (`seed`). The **value
of a split** is the midpoint of the last gradient value of group 1 and the
first of group 2 ✱ (TITAN2's `ienv.cp`, `zenv.cp`, sum(z) `cp` and the
bootstrap change points; its `envcls` holds the last value of group 1
instead, and is not reported).

For a taxon with group sums S1, S2, numbers of samples present P1, P2,
and sizes n1 = g, n2 = n − g:

- IndVal.g (`index = 'indval_g'`, TITAN2's default): A1 = (S1/n1) /
  (S1/n1 + S2/n2), B1 = P1/n1, IV1 = 100 A1 B1; likewise IV2. IndVal
  (`'indval'`, `ivTot = TRUE`): A1 = S1 / (S1 + S2).
- The taxon's IndVal at the split is max(IV1, IV2), its group 1 when IV1
  > IV2, 2 when IV2 > IV1, **0 when they are equal** ✱ (exactly: TITAN2
  reports `maxgrp` 0 for a taxon with the same abundance everywhere). A
  taxon absent from all the samples (possible in a bootstrap) has IndVal
  0 and group 0 ✱.
- **z** = (IV − mean(perm)) / sd(perm), sd with n_perm − 1 ✱ (to 9e-14
  with TITAN2's own draws); when every permuted value is equal (sd 0),
  z = 0 ✱ (TITAN2's z for an absent taxon). A permutation reassigns the
  samples to the split's two groups at random.
- **p-value** = (1 + #{perm ≥ obs}) / **n_perm** ✱ in TITAN2 (min 1/250;
  values up to (n_perm + 1)/n_perm, above 1). mieco uses the usual (1 +
  #) / (1 + n_perm), as every mieco permutation test (documented under
  Differences; with 250 permutations both put the 0.05 cutoff between 11
  and 12 exceedances, so reliability is unchanged). Ties: TITAN2 compares
  values computed by two different code paths (observed and permuted), so
  equal IndVals (common for rare taxa) are counted or not by rounding
  noise ✱ (from 0 to all of the tied permutations, in its own draws);
  mieco computes both the same way and counts values within a relative
  1e-12 as ties (≥).
- **Change point**: the split of the largest z (`change_point = 'z'`,
  TITAN2's `imax = FALSE`, the default) or of the largest IndVal; the
  first such split on ties (`which.max()`) ✱. The taxon's `group`,
  `indval`, `p_value` and `z` are those at that split ✱ (sppmax's
  `maxgrp`, `IndVal`, `obsiv.prob`, `zscore`, which TITAN2 rounds to 2
  and 3 decimals).
- **sum(z)**: at each split, sum(z-) = the sum of z over the taxa whose
  group there is 1, **negative z included** ✱; sum(z+) likewise for group
  2. Community change point: the split of the largest sum ✱. **Filtered**
  sums: the z of every pure and reliable decreaser (increaser) at every
  split, **whatever its group at that split** ✱ (TITAN2's `ivz.f`).
- **Bootstrap** b: n samples drawn with replacement (duplicates are tied
  gradient values, put in random order like any ties), then the whole
  analysis with its own permutations ✱ (TITAN2's gradient values for every
  bootstrap equal those of `sample(n, replace = TRUE)` replayed with its
  seed; 6 of 20 replays matched exactly, the others not: some step of its
  bootstrap pairs rows in a way not pinned down, so mieco follows the
  documented description). Kept per taxon: its change point, group, z and
  p there ✱ (`metricArray`). **purity** = mean(group_b == observed group)
  ✱; **reliability** = mean(p_b ≤ 0.05) ✱; `z_median` = median of z_b ✱;
  change-point quantiles 5, 10, 50, 90, 95% with `quantile(type = 7)` ✱.
  Indicator ("filter") = purity ≥ `min_purity` and reliability ≥
  `min_reliability` (inclusive ✱: reliability exactly 0.95 passes).
  Community: each bootstrap's sum(z-) and sum(z+) maxima, and its
  filtered maxima (the observed analysis's indicator taxa, all splits ✱
  by the same rule as observed; not separately confirmed for the
  bootstraps), with the same quantiles ✱.
- **Low occurrence**: TITAN2 stops ("Minimum taxon occurrence frequency is
  3") when any taxon is in fewer than 3 samples ✱. mieco leaves such
  features out of the analysis (their rows `NA` but `n_present`), so a
  microbiome table needs no filtering first; a feature in every sample
  is analysed (TITAN2 warns, "use of TITAN less than ideal").


## C design (`src/titan.c`)

- **One cumulative pass per taxon and replicate.** A replicate is the
  observed data, a permutation, or a bootstrap (or a permutation of one):
  an array giving, for each position along the gradient, the sample whose
  taxa sit there. For one taxon: scatter its non-zeros into a dense array
  over samples (O(nnz)), walk the positions once forward (prefix sums S1,
  P1) and once backward (suffix S2, P2; no S − S1 cancellation), and
  evaluate every split: O(n) per taxon and replicate, against TITAN2's
  O(n) per taxon, split and replicate (n splits times faster).
- **Permutations shared across splits.** TITAN2 draws each split's
  permutations separately ✱ (replayed exactly: for split k in order,
  `sample(group vector)` n_perm times). mieco draws one permutation of the
  samples per permutation and reads every split off it: the first g of
  the permuted order are a uniformly random group of g, so each split's
  permuted IndVals have exactly TITAN2's distribution (the z scores'
  expectation and variance are the same); only the correlation across
  splits differs, which no statistic uses. This is what makes the
  cumulative pass possible. A supplied `permutations` matrix is read the
  same way (the samples' order along the gradient permuted).
- **Per taxon and replicate**, the permuted maxima for all splits are kept
  (n_perm × splits doubles in a per-thread buffer) for exact two-pass means
  and sds (long double), and exceedance counts.
- **Parallel, independent of `cpus`.** Observed analysis: pieces of
  taxa, each taxon's permutations in order. Bootstraps: one piece per
  bootstrap (its own resample, tie order and permutations, single
  threaded), results written to its own slots; pieces claimed from an
  atomic counter. Sums across taxa are in taxon order inside a piece.
- **Streams.** Observed: permutation k from PCG (seed, k) (perm_source,
  so a matrix works), the tie order from (seed, 0). Bootstrap b: its seed
  s_b from (seed XOR a constant, b), as `pair_seed()`; resample and tie
  order from (s_b, 0), permutation k from (s_b, k).
- **Filtered bootstrap sums** need the indicator taxa, known only after
  every bootstrap. TITAN2 keeps every bootstrap's z profiles (taxa ×
  splits × bootstraps: 400 MB for 1000 taxa, 200 samples, 500 resamples).
  mieco reruns the bootstraps (same streams, so the same resamples) for
  the indicator taxa only: at most the cost of the first pass, usually
  less, and memory stays O(taxa × splits).
- Memory: taxa × splits for each of IndVal, z, p, group (the profiles
  kept in the result), taxa × bootstraps for the bootstrap change points,
  and per thread n_perm × splits doubles plus O(n_perm × n) ints.
- Cost: (n_bootstraps + 1) × (n_perm + 1) × taxa × n. Glades (164 taxa,
  126 samples, 250 × 500): about 2.6e9 inner steps, against TITAN2's
  hour (its vignette: 6–7 s per bootstrap).


## Result

A data frame, kind `c('titan', 'features')`, one row per feature in
`counts` order: `feature`, `n_present` (TITAN2's `freq`), `group` (factor
`z-` / `z+`, `NA` for 0 or a feature left out), `change_point`,
`indval`, `p_value`, `z` (at the change point), then from the bootstraps
(`NA` without): `q05`, `q10`, `q50`, `q90`, `q95` (change-point
quantiles), `purity`, `reliability`, `z_median`, `indicator` (pure and
reliable: TITAN2's `filter` > 0).

Attributes: `method = 'titan'`, `change_point`, `index`, `min_split`,
`n_perm`, `n_bootstraps`, `alpha`, `min_purity`, `min_reliability`,
`splits` (each split's value), `indval`, `z`, `p_values`, `groups`
(features × splits: the profiles, TITAN2's `ivzScores`; groups 0, 1, 2),
`sumz` (a data frame: `split`, `sumz_minus`, `sumz_plus`,
`fsumz_minus`, `fsumz_plus`), `community` (TITAN2's `sumz.cp`: rows
`sumz-`, `sumz+`, `fsumz-`, `fsumz+`; columns `change_point`, `q05` ..
`q95`), `boot_change_points` (features × bootstraps, for the plots),
`boot_sumz` (bootstraps × 4), `gradient` (the sorted values).

## Plots (`?titan_plots`)

- `plot_forest()` (default): each taxon's change point with its 5–95%
  bootstrap interval, decreasers and increasers in two colours, sorted by
  change point within each (TITAN2's `plot_taxa()`: a forest plot of
  change points). Indicator taxa only when there are bootstraps
  (`indicators = TRUE`), else all with p ≤ `alpha`.
- `plot_curve()`: sum(z-) and sum(z+) along the gradient (filtered with
  `filter = TRUE` when there are bootstraps), the community change points
  marked, with their 5–95% bootstrap intervals (TITAN2's `plot_sumz()`).


## Parity and fixtures

**Deterministic parts, to rounding (1e-10 relative):** every taxon's
IndVal and group at every split, its IndVal maximum, its change point
(`ienv.cp`, `zenv.cp` positions), and given the z profile, sum(z).
TITAN2's tie order is random, so the fixture script recovers its order for
its seed (from `env.part()`'s classes) and gives mieco the gradient
jittered within ties into that order (tiny offsets that change no other
order), so mieco's splits are TITAN2's.

**z scores exactly, with TITAN2's own draws:** the fixture script replays
TITAN2's per-split permutations (verified to 9e-14), and stores, for a
few splits, the permuted group vectors and TITAN2's z and p there. A test
turns them into a `permutations` matrix (group 1 first) and checks mieco's
z at that split to 1e-10 and its counts against TITAN2's p (allowing
TITAN2's noisy ties: its count must lie between mieco's > and ≥ counts).

**Stochastic parts, statistically** (PCG cannot replay R's RNG):

- observed z: TITAN2's z (its seed) lies within mieco's range over 20
  seeds widened by 3 permutation-sd for taxa with |z| > 2, and the mean
  absolute difference is small;
- purity and reliability: within binomial error, |diff| ≤ 4 sqrt(p(1 −
  p)/B) + 0.02; the indicator classification agrees on clear-cut taxa
  (purity and reliability ≥ 0.99 or ≤ 0.8 in TITAN2);
- change-point quantiles and community change points: within the
  bootstrap's resolution (a few split values), checked on clear-cut
  taxa;
- the glades comparison (mieco with its defaults against
  `glades.titan`, 250 × 500) run in the fixture script and recorded
  here, not in the tests (GPL data).

**Fixtures** (`data-raw/expected/titan.r`, simulated data only): a 60 ×
24 table with tied gradient values (decreasers, increasers, unimodal,
rare (3 samples), ubiquitous, constant taxa); variants `min_split = 3`,
`ivTot`, `imax`; bootstrapped TITAN2 runs for the statistical checks.

## Tests (`tests/full/test-titan.r`)

The above; `identical()` results for `cpus` 1, 2, 4; dense = sparse =
`margin = 2`; `seed` changes the stochastic parts and not the
deterministic ones; a gradient without ties gives the same results for
any seed (bar permutations); invalid arguments; `n < 2 min_split`;
`permutations = 0` (z, p `NA`; change point by IndVal); `n_bootstraps =
0`; NA in the gradient (left out with a warning); a feature in fewer
than 3 samples; plots run. Smoke line.


## Docs

Rd: the method in words; IndVal and z; splits and ties; the change point
choice and Baker & King (2013) on it; sum(z) and filtering; the bootstrap
diagnostics; that p-values are not tests of significance (the vignette's
warning); normalization; speed. **Differences from TITAN2**: shared
permutations across splits; p-value denominator; ties counted with a
tolerance; z for sd 0; low-occurrence features left out instead of an
error; no `memory`; results not rounded; `sumz.cp` as `community`.


## Decisions made while implementing

(To be filled in.)


## References

- Baker, M. E., & King, R. S. (2010). A new method for detecting and
  interpreting biodiversity and ecological community thresholds.
  *Methods in Ecology and Evolution*, 1, 25–37.
  doi:10.1111/j.2041-210X.2009.00007.x
- King, R. S., & Baker, M. E. (2010). Considerations for analyzing
  ecological community thresholds in response to anthropogenic
  environmental gradients. *Journal of the North American Benthological
  Society*, 29, 998–1008. doi:10.1899/09-144.1
- Baker, M. E., & King, R. S. (2013). Of TITAN and straw men: an appeal
  for greater understanding of community data. *Freshwater Science*, 32,
  489–506. doi:10.1899/12-142.1
- Dufrêne, M., & Legendre, P. (1997). Species assemblages and indicator
  species: the need for a flexible asymmetrical approach. *Ecological
  Monographs*, 67, 345–366.
- Keady, M. M., et al. (2021). *Animal Microbiome*, 3, 85.
  doi:10.1186/s42523-021-00146-9

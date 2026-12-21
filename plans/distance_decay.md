# `distance_decay()`: distance-decay slopes, their test, and slope comparison between groups

**Priority:** 105. **Tier:** derived (least squares on the pairs of a
`dist`, with `mantel()`'s permutation machinery for the slope's p-value);
betapart 1.6.1 (`decay.model()`, `zdep()`; GPL >= 2) is output-only, and
its comparison is written clean room from its documentation and Gómez-
Rodríguez & Baselga (2018). Read [README.md](README.md), then
[mantel_correlogram.md](mantel_correlogram.md) and
[mantel_regression.md](mantel_regression.md).


## Decisions (2026-12-21)

These settle every "ask the user" in this plan; where the text below
still says to ask, this section wins.

- `fit = c('ols', 'glm')`, OLS the default; GLM (Gaussian, log link, by IRLS) as betapart (supervisor's choice, the plan's recommendation).


## Decisions made while implementing (2026-12-21)

- **Signature:** `distance_decay(dm, space, groups = NULL, data = NULL,
  model = 'linear', fit = 'ols', log_space = FALSE, similarity = TRUE,
  permutations = 999L, strata = NULL, compare = TRUE, n_draws = 1000L,
  p_adjust = 'holm', seed = 0L, cpus = n_cpus())`. `space` is read by
  `mantel_inputs()` (as `mantel_correlogram()`'s `y`): a `dist` or square
  distance matrix, coordinates (a table, or two or more column names of
  `data`), or one value per sample (a vector, or one column name: absolute
  differences, for temporal decay).
- **betapart's fits are the GLM's.** `decay.model()` 1.6.1 fits by nonlinear
  least squares (`minpack.lm::nlsLM`), which is the same estimator as a
  Gaussian GLM with a log link; its `first.parameter` is `exp(intercept)`.
  `fit = 'glm'` matches `stats::glm()` (tight epsilon) to about 1e-11 and
  betapart to its tolerance (about 3e-6). The GLM is fitted in C by
  Gauss-Newton (IRLS) steps with step halving, from the null fit
  (`exp(a) = mean(S)`, `b = 0`), so the same code fits the observed pairs,
  each permutation and each bootstrap draw.
- **Combinations that are errors:** `fit = 'glm'` with the linear model
  (it is least squares already); `log_space = TRUE` with the exponential or
  power model (the power model is the exponential on log distance);
  `similarity = FALSE` with the exponential or power model (betapart's
  "dissimilarities" fits `1 - d` too); `similarity = TRUE` with any `d > 1`.
  Zero similarities under the least-squares exponential or power model are
  an error that points to `fit = 'glm'` (which keeps them); no separate
  argument to drop pairs. Distance 0 is fine for the linear and exponential
  models, an error with `log_space` or the power model.
- **The test:** two-sided on the slope. For least squares it is
  `mantel_cor()`'s Pearson correlation of the fit's y and x (verified equal,
  permutation by permutation, to refitting the slope: tests compare the
  p-values from `C_decay_refit()`); for the GLM each permutation is refitted
  (ties within `sqrt(eps) * |b|`). Groups permute their own samples (strata
  subset); a `permutations` matrix is accepted only without `groups`. The
  same `seed` serves every group.
- **The comparison is betapart's `zdep()`, pinned from its outputs:**
  `Z = (b1 - b2) / sd(b1* - b2*)` over draws paired by index, `p = 2
  pnorm(-|Z|)`, then `p_adjust` over the pairs of groups. Its site-block
  resample (Martínez-Santalla et al. 2022), read from the objects
  `boot.coefs.decay()` hands to `nlsLM()` (their data, not betapart's
  code): n samples drawn with replacement, each bringing its n - 1 pairs
  with the group's other (original) samples, then n(n - 1)/2 of those
  n(n - 1) pairs drawn without replacement. mieco draws each block's share
  hypergeometrically and its pairs by a partial shuffle, each draw from PCG
  stream (pair_seed(seed, group), draw). mieco's bootstrap SEs and Z agree
  with betapart's to within their Monte Carlo error (1-2% at 2,000 draws).
  Only slopes are compared (`zdep()` also compares intercepts); `slope_se`
  (the SD of a group's draws) is reported per fit.
- **Result:** kind `distance_decay` (not `test`), a data frame of `group`
  (`NA` without groups), `n_samples`, `n_pairs`, `intercept`, `slope`,
  `p_value`, `r_squared` (pseudo-R^2 `1 - RSS/TSS` for the GLM, betapart's),
  `slope_se`, `halving_distance` (exponential, negative slopes). Parts
  `fits`, `comparisons`, `pairs` (`item1`, `item2`, `group`, `distance`,
  `similarity` or `dissimilarity`). The pairs are stored compactly (sample
  indices) in attribute `pairs`, for the plot.
- **Plot:** `'scatter'` (the generic type): points alpha-blended, a grey
  density of 100 x 100 cells beyond 50,000 pairs, fitted lines or curves per
  group over the group's range, slopes and p-values in the subtitle, the
  model and permutations in the caption; `log = 'x'` with `log_space`.

## What it is

The **distance-decay relationship** (Nekola & White 1999): community
similarity falls as the samples get farther apart. Microbial biogeography
papers fit it in nearly every pipeline the workflow review sampled (8 of
20 environmental papers, usually first in the "mechanism" block):

1. pairwise similarity (1 - Bray-Curtis, Sørensen, 1 - UniFrac) against
   geographic (or environmental, or temporal) distance, often log10;
2. an OLS line, whose **slope is the decay rate** (and, for an exponential
   model, the **halving distance**);
3. its significance by a Mantel test, since pairs are not independent;
4. a **comparison of slopes** between groups (habitats, abundant versus
   rare taxa, seasons), which papers do with ANCOVA (wrong: pairs are not
   independent), `lsmeans`, or betapart's bootstrap `zdep()`.

mieco has the pieces (the distances, `mantel()`, `mantel_regression()`,
`mantel_correlogram()`) but no function that returns the slope, its
test, the curve and the comparison, which is what papers report and plot.

**Demand** (retrieved 2026-12-03). Europe PMC microbiome full-text
mentions 2022-26 (queries end `AND (microbiome OR microbiota) AND
PUB_YEAR:[2022 TO 2026]`): `("distance-decay" OR "distance decay")`
**439**; `("distance-decay relationship" OR "distance decay relationship"
OR "distance-decay of similarity")` 194. OpenAlex citations 2022-26:
Nekola & White (1999, W2162873750) 555. The review's environmental corpus:
2.1% of Methods (under-counted: many papers name it only in Results).
**Demand 3.** **Effort 2.** **D - E = 1.**


## Names

- `distance_decay()`: the relationship's name (rule 5, snake_case). No
  acronym (DDR) as the name; DDR is an alias in the docs.
- Arguments from the glossary: `dm`, `space` (sample positions, as in
  `moran_i()` and `dbmem()`: coordinates, a `dist`, or column names of
  `data`), `groups`, `data`, `permutations`, `strata`, `seed`, `cpus`.
  New: `model`, `log_space`, `similarity`, `compare`; `n_draws` (the
  glossary's name for random draws) for the comparison's resampling.


## Design

### Signature

```r
distance_decay(dm, space, groups = NULL, data = NULL, model = 'linear',
               log_space = FALSE, similarity = TRUE, permutations = 999L,
               strata = NULL, compare = TRUE, n_draws = 1000L,
               p_adjust = 'holm', seed = 0L,
               cpus = n_cpus())
```

- `dm`: a `dist` of community dissimilarities (any mieco metric).
- `space`: as `dbmem()` takes it (coordinates, or a `dist` of geographic
  or temporal distances); great-circle distances for longitude/latitude
  are not computed here (document: pass a `dist` from `geo_dist()`,
  item 131, [geo_dist.md](geo_dist.md)).
- `similarity = TRUE`: the response is \eqn{1 - d} (Nekola & White's
  similarity); `FALSE` keeps \eqn{d}.
- `model`: `'linear'` (\eqn{S = a + b x}; the common microbial choice,
  usually with `log_space = TRUE`), `'exponential'` (\eqn{\ln S = a + b
  x}; halving distance \eqn{-\ln 2 / b}), `'power'` (\eqn{\ln S = a + b
  \ln x}). Exponential and power need \eqn{S > 0}: pairs with \eqn{S = 0}
  are an error unless dropped explicitly. ✱ betapart fits these as GLMs
  with a log link (a different estimator from OLS on \eqn{\ln S}); **ask
  the user** whether to offer `fit = 'ols' / 'glm'` (recommended: OLS by
  default, as Nekola & White and most papers; GLM as betapart, Gaussian
  family with log link, by IRLS in R, if asked).
- `groups`: fit within each group's within-group pairs (between-group
  pairs are left out, as papers do); `NULL` for one fit.

### Statistics

- Per fit: `intercept`, `slope`, `r_squared` (of the pairs' regression),
  `n_pairs`, `halving_distance` (exponential), and the slope's
  **permutation p-value**: permute the samples of `dm` (within `strata`),
  refit; p = (b + 1)/(n + 1), two-sided on \eqn{|b|}. This equals the
  Mantel test of `dm` against `space` (Pearson) because the slope and
  Pearson's r have the same sign and the permutation keeps the variances;
  ✱ verify the equality numerically and then reuse `mantel()`'s C path
  (cheaper than refitting).
- Slope comparison (`compare = TRUE`, two or more groups): every pair of
  groups, the difference of slopes and a p-value by **resampling
  samples** within each group (betapart `zdep()`'s idea: the proportion of
  `n_draws` paired draws in which the order of the two slopes reverses,
  ✱ pin the exact statistic and resampling unit from `zdep()`'s Rd and
  outputs), `p_adjust = 'holm'` across pairs (README's pairwise rule). Each
  draw from its own PCG stream; results independent of `cpus`.

### Result

A data frame of kind `c('distance_decay', 'test')` (✱ the `test` kind
promises one row; with groups this has one per group, so use its own kind
`distance_decay` and say so in `?mieco_kinds`): one row per group with the
statistics above. Attributes `model`, `log_space`, `similarity`,
`comparisons` (a data frame `group1`, `group2`, `slope_diff`, `p_value`,
`p_adjusted`), `pairs` (the fitted pairs' x and y, for the plot; or
recomputed in the plot from `dm` and `space` if size matters).

`plot()`: the generic `'scatter'` type (✱ or a new `'decay'` type if the
scatter code can't draw fitted lines per group): the pairs as points
(alpha-blended; hexbin-style density when they number more than ~50,000),
fitted lines per group, slopes and p-values in the subtitle, the model and
permutations in the caption (README's text rule). Plot types follow `MIECO_PLOTS` in `R/plot_types.r`, which now names
plots generically (`'bar'`, `'scatter'`, `'curve'`, `'null'`, ...): reuse a
generic type wherever one fits, and add a new `plot_<type>()` only when
none does (README, "Result attributes and plots").


## Reference implementations

- `stats::lm()` on the pairs: exact (1e-12) for the coefficients and
  \eqn{R^2} (base R, a stored fixture or computed in the test).
- vegan `mantel(dm, dist(space), method = 'pearson', permutations =
  <matrix>)` with a supplied permutation matrix (output-only, as
  `mantel()`'s own fixtures): equal p-values.
- betapart 1.6.1 `decay.model()` (GLM fits) and `zdep()` (output-only) for
  the GLM option and the comparison, statistically.
  `data-raw/expected/distance_decay.r`.


## Tests

- Fixtures above; all three models; `log_space`; zero similarities;
  identical positions (distance 0: allowed for linear, error for power);
  one group; groups with 2 samples (1 pair: slope `NA`, documented);
  `strata`; `dist` and coordinate `space`.
- `identical()` for cpus 1, 2, 4; smoke line.


## Effort

Low-to-medium: R over existing permutation code, a bootstrap loop, one new
plot.


## References

- Nekola, J. C., & White, P. S. (1999). The distance decay of similarity in
  biogeography and ecology. *Journal of Biogeography*, 26, 867-878.
- Martiny, J. B. H., Eisen, J. A., Penn, K., Allison, S. D., &
  Horner-Devine, M. C. (2011). Drivers of bacterial beta-diversity depend
  on spatial scale. *PNAS*, 108, 7850-7854.
- Gómez-Rodríguez, C., & Baselga, A. (2018). Variation among European
  beetle taxa in patterns of distance decay of similarity suggests a major
  role of dispersal processes. *Ecography*, 41, 1825-1834.
- Baselga, A., & Orme, C. D. L. (2012). betapart: an R package for the
  study of beta diversity. *Methods in Ecology and Evolution*, 3, 808-812.

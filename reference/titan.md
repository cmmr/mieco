# Threshold Indicator Taxa Analysis (TITAN)

Finds where along an environmental gradient each feature (taxon)
changes, and where many change together: Baker & King's (2010) Threshold
Indicator Taxa ANalysis. Every split of the samples, sorted along the
gradient, into a left and a right group is a candidate change point;
each feature's indicator value (IndVal) for the two groups is
standardized by permutation into a z score; a feature's change point is
the split of its largest z, and sums of z over the features that
decrease (z-) and increase (z+) along the gradient locate community
change points. Bootstrap resamples, each analysed in full, give each
feature's purity, reliability and change-point quantiles. Gives the
results of `TITAN2::titan()`, in parallel C on sparse tables.

## Usage

``` r
titan(
  counts,
  gradient,
  data = NULL,
  margin = 1L,
  min_split = 5L,
  permutations = 250L,
  permute = c("split", "gradient"),
  n_bootstraps = 500L,
  change_point = c("z", "indval"),
  index = c("indval_g", "indval"),
  alpha = 0.05,
  min_purity = 0.95,
  min_reliability = 0.95,
  seed = 0L,
  cpus = n_cpus()
)
```

## Arguments

- counts:

  A feature table, such as taxa abundances: a numeric matrix (samples in
  rows, or in columns with `margin = 2`), a sparse matrix from Matrix or
  slam, or a `phyloseq`, `rbiom`, `SummarizedExperiment` or `moxi`
  object. Sparse tables are never made dense. Values must be
  non-negative, and are used as given: see **Normalization**.

- gradient:

  Each sample's value of the environmental gradient (a number): a
  numeric vector with one value per sample, matched to the samples in
  `counts` by name when both are named, else in the same order. Or, when
  `data` is given, the name of one of its numeric columns.

- data:

  Sample metadata: a data frame with one row per sample, holding the
  column named in `gradient`. Rows are matched to the samples in
  `counts` by row name, and rows for other samples are ignored; without
  row names, they must be in the same order as the samples. Default:
  `NULL`. Samples with a missing value (`NA`) in `gradient` are left
  out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- margin:

  The margin containing samples. `1` if samples are rows, `2` if samples
  are columns. Ignored when `counts` is a special object class (e.g.
  `phyloseq`). Default: `1`

- min_split:

  The fewest samples on either side of a split. There must be at least
  `2 * min_split` samples. Baker & King advise at least 3. Default: `5`
  (TITAN2's `minSplt`).

- permutations:

  The number of permutations for each feature's z scores and p-values,
  at least 2. Default: `250` (TITAN2's `numPerm`; its authors suggest
  500 or 1000 for final analyses). Alternatively, with
  `permute = 'gradient'`, a matrix with one permutation of `1:n` per
  row, to use instead of random ones for the observed data: sample `i`
  then takes the abundances of sample `permutations[k, i]`. The
  bootstrap resamples always draw their own.

- permute:

  How the samples are permuted: `'split'` (the default, as TITAN2): for
  each split apart, the samples are put at random into two groups of the
  split's sizes; `'gradient'`: the samples are permuted along the
  gradient, and every split is read off the same permutation, which is
  much faster (by about the number of splits, for features present in
  most samples). See **Permutations**.

- n_bootstraps:

  The number of bootstrap resamples: `0` for none (TITAN2's
  `boot = FALSE`), which leaves the bootstrap columns `NA`. Default:
  `500` (TITAN2's `nBoot`).

- change_point:

  How a feature's change point is chosen: `'z'`, the split of its
  largest z score (the default, TITAN2's `imax = FALSE`), or `'indval'`,
  the split of its largest IndVal (`imax = TRUE`). See **Change
  points**.

- index:

  The indicator value: `'indval_g'` (the default), with each group's
  mean abundance, as Dufrêne & Legendre (1997) and TITAN2's default; or
  `'indval'`, with each group's total abundance (TITAN2's
  `ivTot = TRUE`). The same two indices as
  [`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md)'s.
  `'IndVal.g'` and `'IndVal'` are accepted too.

- alpha:

  The p-value a bootstrap resample's change point must reach to count
  towards `reliability`. Default: `0.05` (fixed in TITAN2).

- min_purity, min_reliability:

  The smallest purity and reliability of an indicator feature
  (inclusive), between 0 and 1. Defaults: `0.95` (TITAN2's `pur.cut`,
  `rel.cut`).

- seed:

  An integer seed for the random permutations, bootstrap resamples and
  the order of tied gradient values. The same seed gives the same
  results, with any `cpus`. Default: `0`.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A data frame with one row per feature, in the order of `counts`, a mieco
result (see [mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of
kind `c("titan", "features")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md);
its plots are described in
[titan_plots](https://cmmr.github.io/mieco/reference/titan_plots.md)),
with columns:

- `feature`: The feature's name (its column number, as text, when
  `counts` has no feature names).

- `n_present`: The number of samples with the feature (TITAN2's `freq`).
  Features in fewer than 3 samples are left out of the analysis, and
  their other columns are `NA`.

- `group`: `"z-"` for a feature more abundant on the low side of its
  change point (a decreaser), `"z+"` for one more abundant on the high
  side (an increaser); `NA` when its two IndVals are equal (TITAN2's
  `maxgrp` 0).

- `change_point`: The gradient value of its change point: the midpoint
  between the last sample below the split and the first above it.

- `indval`: Its IndVal there, from 0 to 100.

- `p_value`: The permutation p-value of that IndVal (see **p-values**).

- `z`: Its z score there.

- `q05`, `q10`, `q50`, `q90`, `q95`: Quantiles of its change point over
  the bootstrap resamples.

- `purity`: The share of resamples whose `group` agrees with `group`.

- `reliability`: The share of resamples whose `p_value` is at most
  `alpha`.

- `z_median`: The median of the resamples' `z`.

- `indicator`: Whether the feature is a pure and reliable indicator:
  `purity >= min_purity` and `reliability >= min_reliability`, with a
  `group` (TITAN2's `filter`).

The bootstrap columns are `NA` with `n_bootstraps = 0`, and for the
features left out.

Attributes: `method` (`"titan"`), `change_point`, `index`, `min_split`,
`n_perm`, `n_bootstraps`, `alpha`, `min_purity`, `min_reliability`;
`community`, the community change points (TITAN2's `sumz.cp`): a data
frame with rows `sumz-`, `sumz+` (the largest sum(z-) and sum(z+)),
`fsumz-`, `fsumz+` (the same, filtered to the indicator features), and
columns `change_point` and the bootstrap quantiles `q05` to `q95`;
`sumz`, the sums along the gradient: a data frame with a row per split
and columns `split` (its gradient value), `sumz_minus`, `sumz_plus`,
`fsumz_minus`, `fsumz_plus`; the profiles behind them, features
\\\times\\ splits matrices `indval`, `z`, `p_values` and `groups` (0, 1
for z-, 2 for z+), with `splits` (each split's gradient value);
`boot_change_points` (features \\\times\\ resamples) and `boot_sumz`
(resamples \\\times\\ 4: the change points of sum(z-), sum(z+), and the
filtered ones), for the plots; and `gradient`, the gradient's values in
increasing order.

## Details

**Splits and indicator values**

The \\n\\ samples are sorted along the gradient, and split after the
\\g\\-th for \\g\\ = `min_split`, ..., \\n -\\ `min_split`: \\n - 2\\
`min_split` \\+ 1\\ splits. For a feature whose values sum to \\S_1\\
over the \\n_1 = g\\ samples below a split and \\S_2\\ over the \\n_2\\
above, present in \\P_1\\ and \\P_2\\ of them, the indicator value of
the low side is \$\$IV_1 = 100 \frac{S_1 / n_1}{S_1 / n_1 + S_2 / n_2}
\frac{P_1}{n_1}\$\$ (specificity, from the groups' mean abundances,
times fidelity; with `index = 'indval'`, \\S_1 / (S_1 + S_2)\\), and
likewise \\IV_2\\. The feature's IndVal at the split is the larger, and
its `group` the side it is on.

**Tied gradient values** are put in a random order (from `seed`) and
split like any others, as TITAN2 does, so a split can fall between
samples with the same value; its gradient value is then that value. The
results at such splits depend on the order drawn.

**z scores**

IndVal depends on the sizes of the two groups, so it is standardized:
the samples are permuted along the gradient, the IndVal recomputed for
every split, and \\z = (IV - \bar{IV}\_{perm}) / sd(IV\_{perm})\\. A
large z means the feature's abundance and occurrence change sharply at
the split. When every permuted IndVal is the same (sd 0), z is 0.

**Permutations**

With `permute = 'split'`, as in TITAN2, each split's z score comes from
permutations of its own, so the Monte Carlo errors of neighbouring
splits are independent; with `'gradient'`, every split's comes from the
same permutations, and the errors of neighbouring splits are alike. Each
split's z has the same distribution either way, but where z peaks (the
change point) varies more with `'split'`, and bootstrap change-point
intervals are wider: on simulated data with 100 permutations, the 5% to
95% intervals of 12 clear-cut taxa were 15 units wide on average with
TITAN2, 14 with `'split'` and 10 with `'gradient'`; with 500
permutations they narrow (to about 8 and 7), because both converge to
the same values as permutations grow. So `'gradient'` is closer, at a
given number of permutations, to what many permutations would give, and
is much faster; `'split'` gives TITAN2's results.

**Change points**

A feature's change point is the split of its largest z (the first, on
ties), or with `change_point = 'indval'` of its largest IndVal. Baker &
King (2013) discuss the choice: the z maximum is the default, and the
IndVal maximum avoids a bias of z towards the gradient's ends that the
permutations can introduce. `group`, `indval`, `p_value` and `z` are
those at the change point.

**Community change points: sum(z)**

At each split, the z scores of the features that are decreasers there
are summed into sum(z-), negative ones included, and those of the
increasers into sum(z+). Their peaks are where many features change
together: the community change points (`community`). The filtered sums
add, at every split, the z scores of the indicator features of each
direction (whatever their group at that split), so that impure or
unreliable features don't make peaks; Baker & King recommend checking
that both show the same pattern.

**Bootstrap: purity and reliability**

Each resample draws \\n\\ samples with replacement (copies of a sample
are tied gradient values), and runs the whole analysis, with its own
permutations. A feature's **purity** is the share of resamples that give
it the same direction (z- or z+), and its **reliability** the share in
which its change point has a p-value of at most `alpha`. Features with
both at least 0.95 are robust indicators; quantiles of the resamples'
change points show how precisely their change points are known, and
those of the resamples' sum(z) maxima the community change points'.
Baker & King (2013) advise interpreting only bootstrapped results.

**p-values**

\\p = (1 + \\\\perm \ge obs\\) / (1 + n\_{perm})\\, with permuted
IndVals within a relative \\10^{-12}\\ of the observed one counting as
equal. They are not tests of significance: each feature's change point
is the best of many splits, and many features are analysed. TITAN2's
vignette says so, and uses them only for reliability.

**Normalization**

Specificity uses abundances and fidelity only presence, as in
[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md):
give relative abundances (`normalize(counts, 'percent')`) unless the
samples' totals are comparable. Baker & King used log-transformed
densities, and note that transformation is usually unnecessary. Features
present in fewer than 3 samples are left out (TITAN2 refuses such
tables); a feature present in every sample can still change in
abundance, but TITAN suits features that come and go.

**Speed and memory**

A feature's IndVal at every split takes one pass over the samples
(cumulative sums along the gradient). With `permute = 'gradient'`, so
does each permutation; with `'split'`, each permutation of each split
visits only the samples that have the feature, so it costs splits
\\\times\\ the feature's occurrences. On TITAN2's example (126 samples,
164 taxa, 250 permutations, 500 resamples), which TITAN2 runs in about
an hour on one core, mieco takes about 5 minutes on one core (2.5 with
four) with `'split'`, and 10 seconds on four with `'gradient'`.
Resamples run in parallel, each with its own random streams, so results
are identical for any `cpus`. Memory is a few features \\\times\\ splits
matrices, and the resamples' z profiles while they fit in 256 MB; beyond
that, the resamples are run a second time, for the indicator features
only, to sum their z scores.

**Differences from TITAN2::titan()**

- `permute = 'gradient'` is an addition: TITAN2 always permutes each
  split apart (`'split'`).

- p-values are \\(1 + \\) / (1 + n\_{perm})\\, where TITAN2's are \\(1 +
  \\) / n\_{perm}\\ (which can exceed 1). With 250 permutations both put
  the 0.05 cutoff between 11 and 12 permuted values at least as large,
  so reliability is the same. TITAN2 counts permuted values equal to the
  observed one, or not, by rounding noise; mieco counts them all.

- Features present in fewer than 3 samples are left out, where TITAN2
  stops with an error.

- Random numbers come from mieco's own generator (PCG, with `seed`), so
  z scores, p-values and the bootstrap results differ from TITAN2's by
  sampling error. IndVals, groups and change points by IndVal are the
  same, given the same order of tied gradient values.

- Results are not rounded (TITAN2 rounds `sppmax`'s IndVal and z to 2
  decimals); `sppmax` is the data frame, `sumz.cp` is `community`, `ivz`
  and `ivz.f` are `sumz`, `ivzScores` is the four profile matrices.
  There is no `memory` argument: memory is never short.

## Same names in other packages

`TITAN2::titan()`, which `titan()` masks when both packages are
attached.

## References

Baker, M. E., & King, R. S. (2010). A new method for detecting and
interpreting biodiversity and ecological community thresholds. *Methods
in Ecology and Evolution*, 1, 25-37.
[doi:10.1111/j.2041-210X.2009.00007.x](https://doi.org/10.1111/j.2041-210X.2009.00007.x)

Baker, M. E., & King, R. S. (2013). Of TITAN and straw men: an appeal
for greater understanding of community data. *Freshwater Science*, 32,
489-506. [doi:10.1899/12-142.1](https://doi.org/10.1899/12-142.1)

Dufrêne, M., & Legendre, P. (1997). Species assemblages and indicator
species: the need for a flexible asymmetrical approach. *Ecological
Monographs*, 67, 345-366.
[doi:10.1890/0012-9615(1997)067\[0345:SAAIST\]2.0.CO;2](https://doi.org/10.1890/0012-9615%281997%29067%5B0345%3ASAAIST%5D2.0.CO%3B2)

King, R. S., & Baker, M. E. (2010). Considerations for analyzing
ecological community thresholds in response to anthropogenic
environmental gradients. *Journal of the North American Benthological
Society*, 29, 998-1008.
[doi:10.1899/09-144.1](https://doi.org/10.1899/09-144.1)

## See also

[`indicator_species()`](https://cmmr.github.io/mieco/reference/indicator_species.md),
[titan_plots](https://cmmr.github.io/mieco/reference/titan_plots.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # Two taxa that decline along a gradient, two that increase, one
    # everywhere.
    set.seed(1)
    env <- sort(runif(40, 0, 100))
    x <- cbind(
      a = rpois(40, ifelse(env < 40, 8, 1)),
      b = rpois(40, ifelse(env < 60, 5, 0)),
      c = rpois(40, ifelse(env > 50, 6, 0)),
      d = rpois(40, env / 10),
      e = rpois(40, 4) + 1 )
    res <- titan(x, env, n_bootstraps = 50, cpus = 1)
    res
#> TITAN (IndVal.g, change points at z maxima)
#> 250 permutations, 50 bootstrap resamples; 4 pure and reliable indicators (2 z-, 2 z+)
#> Community change points (sum(z) maxima, with bootstrap quantiles):
#>        change_point  q05  q10  q50  q90  q95
#> sumz-          53.5 48.5 48.8 59.4 62.6 63.0
#> sumz+          49.6 44.7 48.6 53.5 57.9 62.6
#> fsumz-         53.5 48.8 49.2 57.3 62.6 62.8
#> fsumz+         49.6 44.7 49.0 53.5 57.3 60.4
#> # A data.frame: 5 × 16
#>   feature n_present group change_point indval p_value     z   q05   q10   q50
#>   <chr>       <int> <fct>        <dbl>  <dbl>   <dbl> <dbl> <dbl> <dbl> <dbl>
#> 1 a              33 z-            44.7   87.2 0.00398  8.05  39.2  39.9  45.1
#> 2 b              23 z-            53.5   92   0.00398 10.9   54.9  56.1  61.4
#> 3 c              19 z+            48.8   90.5 0.00398 11.4   48.9  49.2  53.5
#> 4 d              37 z+            30.4   85.4 0.00398  7.64  20.5  21.2  30.4
#> 5 e              40 z-            72.1   54.2 0.147    1.28  19.6  20.9  61.4
#> # … 6 more columns: q90 <dbl>, q95 <dbl>, purity <dbl>, reliability <dbl>,
#> #   z_median <dbl>, indicator <lgl>
    attr(res, 'community')
#>        change_point      q05      q10      q50      q90      q95
#> sumz-      53.52763 48.46589 48.78107 59.35966 62.60760 63.01818
#> sumz+      49.56203 44.66773 48.55684 53.52763 57.94092 62.56631
#> fsumz-     53.52763 48.78107 49.18465 57.28534 62.56198 62.81289
#> fsumz+     49.56203 44.66773 48.96818 53.52763 57.32850 60.40170

    plot(res)
#> Plotting with plot_forest(). Also available for this object: plot_curve().

    plot_curve(res)
```

# Multi-Response Permutation Procedure (MRPP)

Tests whether samples are more similar to the other samples in their
group than to samples in other groups. Gives the same statistics as
`vegan::mrpp()`: the observed and expected weighted mean within-group
distance (\\\delta\\), the chance-corrected within-group agreement
\\A\\, the mean distance within each group, and a permutation p-value.
Also gives the standardized effect size \\z\\ that
`summary(vegan::permustats())` reports. Computes them in parallel C,
straight from the distances.

## Usage

``` r
mrpp(
  dm,
  groups,
  data = NULL,
  weights = "n",
  pairwise = FALSE,
  p_adjust = "holm",
  permutations = 999L,
  strata = NULL,
  seed = 0L,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- dm:

  A `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md), or a
  symmetric numeric matrix of distances. Must not contain `NA`s or
  negative values.

- groups:

  Each sample's group: a vector or factor with one value per sample,
  matched to the samples in `dm` by name when both are named, else in
  the same order as `dm`. Or, when `data` is given, the name of one of
  its columns (or a vector with one value per row of `data`). Values are
  treated as categories, even if they are numbers.

- data:

  Optional sample metadata: a data frame with one row per sample,
  holding `groups` (and `strata`) as columns. Rows are matched to the
  samples in `dm` by row name, and rows for other samples are ignored;
  without row names, they must be in the same order as `dm`. Default:
  `NULL`. Samples with a missing value (`NA`) in a variable the call
  uses are left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- weights:

  How to weight each group's mean within-group distance in \\\delta\\,
  by its number of samples \\n\\:

  - `'n'`: \\n\\, as recommended by Mielke & Berry (2001). The default,
    and `vegan::mrpp()`'s `weight.type = 1`.

  - `'n-1'`: \\n - 1\\. `weight.type = 2`.

  - `'n(n-1)'`: \\n(n - 1)\\, the number of pairs of samples, so that
    \\\delta\\ is the mean of all within-group distances.
    `weight.type = 3`.

  `1`, `2`, or `3` are also accepted, as in `vegan::mrpp()`.

- pairwise:

  Also test each pair of groups: run the same test on just the two
  groups' samples, for every pair, and adjust the pairs' p-values for
  multiple testing with `p_adjust`. See **Pairwise comparisons**.
  Default: `FALSE`.

- p_adjust:

  With `pairwise = TRUE` (or `split`), how to adjust the pairs' p-values
  for multiple testing: one of
  [`stats::p.adjust.methods`](https://rdrr.io/r/stats/p.adjust.html)
  (`'holm'`, `'hochberg'`, `'hommel'`, `'bonferroni'`, `'BH'`, `'BY'`,
  `'fdr'`, or `'none'`), matched as
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html) matches
  them. Giving it without either is an error. Default: `'holm'`.

- permutations:

  The number of permutations. Default: `999`. Alternatively, a matrix
  with one permutation of `1:n` per row, as from
  `permute::shuffleSet()`, to use instead of random ones.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures. With `data`, the name of one of its columns, or a
  vector with one value per row of `data`. Without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order. Default: `NULL` (free
  permutation).

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-values. Default: `0`

- split:

  To run the test separately within each level of a column of `data`
  (each body site, say), on the distances between that level's samples:
  its name, or one value per sample, as `groups`. The result then has a
  row per level, with p-values adjusted over all of them, and a chart of
  them: see "Splitting" below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md)
  (which says how it differs from `strata`). `NULL` (the default) for
  one test of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels together, `'level'` within each level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A mieco result (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)) of kind
`c("mrpp", "test")`: a list, which prints as a summary.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives its
first four fields as one row, with the same columns as mieco's other
permutation tests. Its fields:

- `statistic`: The observed \\\delta\\, named `delta`: the weighted mean
  of the groups' mean within-group distances.

- `p_value`: The permutation p-value: the proportion of permutations,
  counting the observed one, with a \\\delta\\ as small as or smaller
  than the observed one.

- `z`: The standardized effect size,
  `(delta - mean(delta_perm)) / sd(delta_perm)`. Negative when samples
  are closer within groups than expected by chance.

- `n_perm`: The number of permutations.

- `expected_delta`: The expected \\\delta\\ under the null hypothesis:
  the mean of all the distances.

- `A`: Chance-corrected within-group agreement,
  `1 - delta / expected_delta`.

- `class_delta`: Each group's mean within-group distance (`NA` for a
  group of one sample).

- `class_n`: Each group's number of samples.

- `weights`: The `weights` used.

- `pairwise`: With `pairwise = TRUE`, a data frame with one row per pair
  of groups, named like `"a-b"`, and columns `delta`, `A`, `z`, `n` (the
  pair's samples), `n_perm`, `p_value`, and `p_adjusted`. See **Pairwise
  comparisons**. Otherwise `NULL`.

- `p_adjust`: With `pairwise = TRUE`, the `p_adjust` method used.
  Otherwise `NULL`.

- `permutation`: How samples were permuted: `'free'`, `'within strata'`,
  or `'supplied matrix'`.

Attribute `delta_perm` holds the \\\delta\\ of each permutation, as
`vegan::mrpp()`'s `boot.deltas`.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) or
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)).

## Details

**Method**

MRPP (Mielke et al. 1976; Mielke & Berry 2001) asks whether samples in
the same group are closer to each other than samples drawn at random.
With \\\bar{d}\_g\\ the mean distance between the \\n_g (n_g - 1) / 2\\
pairs of samples in group \\g\\, the test statistic is their weighted
mean \$\$\delta = \sum_g C_g \bar{d}\_g, \quad C_g = w_g / \sum_h
w_h\$\$ with weights \\w_g\\ from `weights`. Groups of one sample have
no pairs, so they are left out, as in `vegan::mrpp()`. The expected
value of \\\delta\\ over all permutations of the samples is the mean of
all the distances, and the chance-corrected within-group agreement is
\\A = 1 - \delta / E(\delta)\\ (McCune & Grace 2002): 1 when samples are
identical within groups, 0 when groups are no more alike than chance,
and negative when they are less alike.

For each permutation, the group labels are shuffled among the samples
and \\\delta\\ is recomputed. The p-value is \\(1 + \\\\\delta\_{perm}
\le \delta\\) / (1 + permutations)\\. As in `vegan::mrpp()`, permuted
values within `sqrt(.Machine$double.eps)` of the observed one count as
ties. The standardized effect size \\z\\ compares the observed
\\\delta\\ with the permuted ones, using their mean and (sample)
standard deviation, as `summary(vegan::permustats())` does. It is `NA`
with fewer than two permutations, or when every permutation gives the
same \\\delta\\.

**Speed and memory**

With \\S_g\\ the sum of the distances within group \\g\\, \\\delta =
\sum_g c_g S_g\\ for constants \\c_g\\. So each permutation costs one
comparison per pair of samples, read straight from `dm`, with no \\n
\times n\\ matrix. Many permutations share each pass over the distances,
and permutations run in parallel.

**Reproducibility**

The permutations come from `seed`, not from R's random number generator,
so [`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect, and
each permutation has a random number stream of its own. Results are
identical from run to run and for any number of `cpus`. The random
permutations differ from `vegan::mrpp()`'s, so p-values and \\z\\ agree
with it only up to sampling error, unless the same `permutations` matrix
is given to both.

**Differences from vegan::mrpp()**

- `mrpp()` takes distances, not a community table: compute them first
  with
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md) or
  a metric function such as
  [`bray()`](https://cmmr.github.io/mieco/reference/bray.md).

- `A` is reported even with `permutations = 0`; `vegan::mrpp()` gives
  `NA` then.

- A group of one sample has a `class_delta` of `NA`, where
  `vegan::mrpp()` has `NaN`.

- `mrpp()` does not compute the classification strength (`CS`), which
  `vegan::mrpp()` also leaves `NA`.

- `strata` permutes freely within strata. For other restricted designs,
  pass a `permutations` matrix from `permute::shuffleSet()`.

## Pairwise comparisons

With `pairwise = TRUE`, each pair of groups is also tested on its own,
as q2-diversity's `beta_group_significance(pairwise=True)` does: the
distances are cut down to the two groups' samples, and the same test is
run on them, with the same number of `permutations`, the same `strata`
(cut down too), and the test's other arguments. The overall test is
unchanged.

- **Permutations:** Each pair has random permutations of its own, drawn
  from `seed` and the pair's position in the table, never from the
  number of `cpus`. So a pair's p-value is reproducible, but differs (by
  sampling error) from that of the same test run by hand on the pair's
  samples with the same `seed`. A supplied `permutations` matrix is cut
  down to each pair's samples by following each permutation's cycles:
  each of the pair's samples goes to the next of the pair's samples on
  its cycle. That gives a permutation of the pair's samples, uniformly
  distributed when the full one is, which keeps any restriction the
  matrix has, such as permuting only within strata.

- **Multiple testing:** The pairs' permutation p-values are adjusted
  together with `stats::p.adjust(method = p_adjust)`. The default,
  Holm's method, controls the family-wise error rate whatever the
  dependence between the pairs' tests. `'BH'` controls the false
  discovery rate instead, as q2-diversity's q-values do. The raw
  p-values are kept as well.

- **Pairs that can't be tested:** A pair the test can't be run on, such
  as two groups of one sample each, gets `NA`s, with a warning, rather
  than an error. A test's other warnings for a pair, such as all of its
  distances being 0, are passed on, naming the pair.

The `pairwise` field of the result is a data frame with one row per pair
of groups, named like `"a-b"`, in the order of the groups' factor levels
(sorted values, for other vectors). Its columns are the test's
statistics for the pair, `z`, `n` (the pair's number of samples),
`n_perm`, `p_value` (unadjusted) and `p_adjusted`. The `p_adjust` field
names the method, and [`print()`](https://rdrr.io/r/base/print.html)
shows both.

## Splitting

`split = "Body Site"` runs the function within each level of that
column, as if it were called on each level's samples alone, and combines
what it returns:

- **One result, of the same kind.** Every table has the split column
  first, a factor in the order of the levels (a factor's own, else
  sorted), and a column `reason` last.
  [`split_level()`](https://cmmr.github.io/mieco/reference/mieco_split.md)
  gives one level's ordinary result.

- **P-values are adjusted over all the levels** (`split_adjust = "all"`,
  by `p_adjust`): `p_adjusted` corrects for every level tested, within
  each metric (and model term), and for differential abundance for every
  feature of every level. Where a pairwise test compares several pairs,
  over every pair of every level. With `split_adjust = "level"`, each
  level is adjusted alone. `p_value` is never adjusted.

- **A level that can't be tested** (one group only, too few samples) is
  a row of `NA`s, with the `reason`, and doesn't count in the
  adjustment.

- **Plots** draw a panel per level, or one figure with the levels inside
  it. A plot that can do neither is an error that names those that can.

**`split` is not `strata`.** `strata` belongs to one test of all the
samples, which compares only samples of the same block (a subject, a
study): one p-value, for "does the effect hold, given that the blocks
differ?". `split` makes a separate analysis in each level: a p-value per
level, for "what is the effect in each level?". Both can be given, for
different columns.

**Separate tests don't compare the levels.** An effect that is
significant in the gut and not in the mouth is not evidence that the two
sites differ: the difference between significant and not significant may
itself be far from significant. To ask whether the effect differs
between levels, fit one model with the interaction, such as
`alpha_lm(x, ~ diet * site, data)`,
`permanova(dm, ~ diet * site, data, by = "margin")` or
`da_lm(counts, ~ diet * site, data)`.
[`print()`](https://rdrr.io/r/base/print.html) ends with that call, in
your columns' names. See
[mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md) for
an example.

## References

McCune, B., & Grace, J. B. (2002). *Analysis of Ecological Communities*.
MjM Software Design, Gleneden Beach, Oregon. Chapter 24.

Mielke, P. W., Berry, K. J., & Johnson, E. S. (1976). Multi-response
permutation procedures for a priori classifications. *Communications in
Statistics - Theory and Methods*, 5(14), 1409-1424.
[doi:10.1080/03610927608827451](https://doi.org/10.1080/03610927608827451)

Mielke, P. W., & Berry, K. J. (2001). *Permutation Methods: A Distance
Function Approach*. Springer, New York.
[doi:10.1007/978-1-4757-3449-2](https://doi.org/10.1007/978-1-4757-3449-2)

## See also

[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 30 samples in three treatment groups. The 'high' group has more
    # of the first five genera.
    set.seed(1)
    counts <- matrix(rpois(30 * 20, 5), 30, 20)
    rownames(counts) <- paste0('S', 1:30)
    meta <- data.frame(
      row.names = rownames(counts),
      treatment = rep(c('ctrl', 'low', 'high'), each = 10),
      site      = rep(c('A', 'B'), 15) )
    high <- meta$treatment == 'high'
    counts[high, 1:5] <- counts[high, 1:5] + 5

    dm <- bray(counts)

    # Are samples more alike within treatment groups?
    res <- mrpp(dm, 'treatment', meta)
    res
#> Multi-response permutation procedure (MRPP) of Bray-Curtis Dissimilarity
#> 
#> delta = 0.2244, p = 0.001, z = -7.092
#> Permutations: 999 (free)
#> 
#> Mean within-group distances (weights: n):
#>         ctrl   high    low
#> delta 0.2443 0.1757 0.2531
#> n         10     10     10
#> 
#> Expected delta: 0.2438
#> Chance-corrected within-group agreement A: 0.07954

    # Each group's mean within-group distance, and the permutations.
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_null().

    plot(res, type = 'null')


    # The same, with the groups as a vector.
    res <- mrpp(dm, meta$treatment)
    as.data.frame(res)
#>   test stat_name statistic p_value         z n_perm n_samples
#> 1 mrpp     delta 0.2243903   0.001 -7.092492    999        30

    # Permuting only within sites.
    mrpp(dm, 'treatment', meta, strata = 'site')
#> Multi-response permutation procedure (MRPP) of Bray-Curtis Dissimilarity
#> 
#> delta = 0.2244, p = 0.001, z = -7.31
#> Permutations: 999 (within strata)
#> 
#> Mean within-group distances (weights: n):
#>         ctrl   high    low
#> delta 0.2443 0.1757 0.2531
#> n         10     10     10
#> 
#> Expected delta: 0.2438
#> Chance-corrected within-group agreement A: 0.07954

    # Each pair of treatments, with Holm-adjusted p-values.
    mrpp(dm, 'treatment', meta, pairwise = TRUE)$pairwise
#>               delta           A         z  n n_perm p_value p_adjusted
#> ctrl-high 0.2100255  0.11073465 -9.018947 20    999   0.001      0.003
#> ctrl-low  0.2487199 -0.01162824  1.196003 20    999   0.896      0.896
#> high-low  0.2144254  0.08957766 -7.555044 20    999   0.001      0.003
```

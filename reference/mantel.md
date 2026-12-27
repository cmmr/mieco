# Mantel Test

Tests whether two distance matrices are correlated: for instance,
whether samples with more different communities are also further apart,
or more different in pH. Gives the same statistic as `vegan::mantel()`
(Pearson, Spearman, or Kendall correlation), with permutation p-values.
Computes them in parallel C, straight from the distances, without the
\\n \times n\\ matrices that `mantel()` builds for every permutation.
[`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)
removes the effect of a third distance matrix.

## Usage

``` r
mantel(
  dm,
  y,
  data = NULL,
  method = "pearson",
  permutations = 999L,
  strata = NULL,
  alternative = "greater",
  seed = 0L,
  p_adjust = "holm",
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
  negative values. Its samples are the ones permuted.

- y:

  The distances to correlate with `dm`: a `dist` object or a symmetric
  numeric matrix, like `dm`, matched to `dm`'s samples by name when both
  have names, otherwise in the same order. Or numeric values, such as
  age or pH, whose absolute differences (as `stats::dist(y)`) are the
  distances: with `data`, the name of one of its numeric columns or a
  vector with one value per row of `data`; without `data`, a vector with
  one value per sample, matched to the samples by name when it has
  names, otherwise in the same order.

- data:

  Optional sample metadata: a data frame with one row per sample, whose
  columns `y` and `strata` can name. Rows are matched to the samples in
  `dm` by row name, and rows for other samples are ignored; without row
  names, they must be in the same order as `dm`. Default: `NULL`.
  Samples with a missing value (`NA`) in a variable the call uses are
  left out, with a warning: see
  [mieco_missing](https://cmmr.github.io/mieco/reference/mieco_missing.md).

- method:

  The correlation coefficient: `'pearson'`, `'spearman'`, or `'kendall'`
  (tau-b), as in [`stats::cor()`](https://rdrr.io/r/stats/cor.html).
  Default: `'pearson'`.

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

- alternative:

  Which correlations count as more extreme than the observed one:
  `'greater'` (more positive, as in `vegan::mantel()`), `'less'` (more
  negative), or `'two.sided'` (larger in absolute value). Default:
  `'greater'`.

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-values. Default: `0`

- p_adjust:

  With `split`, how to adjust the levels' p-values: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Giving
  it without `split` is an error. Default: `'holm'`.

- split:

  To run the test separately within each level of a column of `data`
  (each body site, say), on the distances between that level's samples:
  its name, or one value per sample, as `y`. The result then has a row
  per level, with p-values adjusted over all of them, and a chart of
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
`c("mantel", "test")`: a list with:

- `statistic`: The Mantel statistic, `c(r = ...)`: the correlation of
  `dm` and `y`. `vegan::mantel()`'s `statistic`.

- `p_value`: The permutation p-value.

- `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.

- `n_perm`: The number of permutations.

- `method`: The correlation coefficient: `'pearson'`, `'spearman'`, or
  `'kendall'`.

- `alternative`: `'greater'`, `'less'`, or `'two.sided'`.

- `partial`: `FALSE` (it is `TRUE` from
  [`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md)).

- `n`: The number of samples.

- `permutation`: How samples were permuted: `'free'`, `'within strata'`,
  or `'supplied matrix'`.

Attribute `r_perm` is a vector of the statistics of the permutations, as
`vegan::mantel()`'s `perm`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
main results as one row, and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(see
[test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)).

## Details

**Method**

The Mantel test (Mantel 1967; Legendre & Legendre 2012) correlates the
\\n(n-1)/2\\ distances of `dm` with the matching distances of `y`. The
distances aren't independent of one another, so the p-value comes from
permutations of the samples: the rows and columns of `dm` are shuffled
together, `y` is held fixed, and the correlation is recomputed. The
p-value is the proportion of permutations, counting the observed one,
with a correlation at least as extreme: \\(1 + \\\\r\_{perm} \ge r\\) /
(1 + permutations)\\ for `alternative = 'greater'`. As in
`vegan::mantel()`, permuted statistics within
`sqrt(.Machine$double.eps)` of the observed one count as ties.

**Speed and memory**

`dm` and `y` are centred and scaled once (after ranking them, for
Spearman), so each permuted correlation is one pass over the distances,
reading `dm` through the permutation: \\O(n^2)\\ per permutation, with
no \\n \times n\\ matrix. Kendall's tau-b is counted with Knight's
(1966) merge sort, in \\O(n^2 \log n)\\ per permutation, where
[`stats::cor()`](https://rdrr.io/r/stats/cor.html) takes \\O(n^4)\\.
Permutations run in parallel.

**Reproducibility**

The permutations come from `seed`, not from R's random number generator,
so [`set.seed()`](https://rdrr.io/r/base/Random.html) has no effect, and
each permutation has a random number stream of its own. P-values are
identical from run to run and for any number of `cpus`. The random
permutations differ from `vegan::mantel()`'s, so p-values agree with it
only up to sampling error, unless the same `permutations` matrix is
given to both.

**Differences from vegan::mantel()**

- `y` may also be a numeric vector, one value per sample, or the name of
  a column of `data`.

- Samples are matched by name between `dm`, `y`, `data`, and `strata`.

- `alternative` adds lower-tail and two-sided tests.

- There's no `na.rm`: distances must not be `NA`.

- When there are fewer possible permutations than requested,
  `vegan::mantel()` (via `permute`) runs each of them once instead.
  `mantel()` always draws random permutations.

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

Knight, W. R. (1966). A computer method for calculating Kendall's tau
with ungrouped data. *Journal of the American Statistical Association*,
61(314), 436-439.
[doi:10.1080/01621459.1966.10480879](https://doi.org/10.1080/01621459.1966.10480879)

Legendre, P., & Legendre, L. (2012). *Numerical Ecology* (3rd ed.),
section 10.5. Elsevier.

Mantel, N. (1967). The detection of disease clustering and a generalized
regression approach. *Cancer Research*, 27(2), 209-220.

## See also

[`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md),
[`mantel_correlogram()`](https://cmmr.github.io/mieco/reference/mantel_correlogram.md),
[`mantel_regression()`](https://cmmr.github.io/mieco/reference/mantel_regression.md),
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md),
[`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md)

[mieco_seed](https://cmmr.github.io/mieco/reference/mieco_seed.md), on
seeds and random numbers.

## Examples

``` r
    # 30 samples along a pH gradient, which shifts the first five genera.
    set.seed(1)
    counts <- matrix(rpois(30 * 20, 5), 30, 20)
    rownames(counts) <- paste0('S', 1:30)
    ph <- setNames(round(runif(30, 6, 8), 1), rownames(counts))
    counts[, 1:5] <- counts[, 1:5] + round(4 * (ph - 6))

    dm <- bray(counts)

    # Are samples that differ more in pH also more different in
    # community composition?
    res <- mantel(dm, ph)
    res
#> Mantel test (Pearson) of Bray-Curtis Dissimilarity
#> 
#> r = 0.593, p = 0.001, z = 9.853
#> Permutations: 999 (free)
#> 
#> Correlation: Pearson's product-moment correlation
#> Alternative: greater (r is more positive than by chance)
#> Samples: 30
    plot(res)


    # With rank correlation.
    mantel(dm, ph, method = 'spearman')
#> Mantel test (Spearman) of Bray-Curtis Dissimilarity
#> 
#> r = 0.5528, p = 0.001, z = 10.14
#> Permutations: 999 (free)
#> 
#> Correlation: Spearman's rank correlation rho
#> Alternative: greater (r is more positive than by chance)
#> Samples: 30

    # The same as a column of sample metadata.
    meta <- data.frame(row.names = rownames(counts), ph = ph)
    mantel(dm, 'ph', data = meta, method = 'spearman')
#> Mantel test (Spearman) of Bray-Curtis Dissimilarity
#> 
#> r = 0.5528, p = 0.001, z = 10.14
#> Permutations: 999 (free)
#> 
#> Correlation: Spearman's rank correlation rho
#> Alternative: greater (r is more positive than by chance)
#> Samples: 30

    # Two distance matrices.
    mantel(dm, dist(counts[, 6:20]))
#> Mantel test (Pearson) of Bray-Curtis Dissimilarity
#> 
#> r = 0.4893, p = 0.001, z = 6.32
#> Permutations: 999 (free)
#> 
#> Correlation: Pearson's product-moment correlation
#> Alternative: greater (r is more positive than by chance)
#> Samples: 30
```

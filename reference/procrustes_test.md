# Procrustes Randomization Test (PROTEST)

Tests whether two ordinations of the same samples agree better than
chance: PROTEST (Jackson 1995; Peres-Neto & Jackson 2001). The statistic
is the symmetric Procrustes correlation, \\r = \sqrt{1 - m^2}\\, from
[`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)
with `symmetric = TRUE`, and its p-value comes from permutations of
`ord`'s samples. Gives the same statistic as `vegan::protest()`, and the
same p-values for the same permutations, computed in parallel C.

## Usage

``` r
procrustes_test(
  ord,
  target,
  axes = NULL,
  n_axes = 3L,
  permutations = 999L,
  strata = NULL,
  seed = 0L,
  p_adjust = "holm",
  data = NULL,
  split = NULL,
  split_adjust = c("all", "level"),
  cpus = n_cpus()
)
```

## Arguments

- ord:

  The ordination to rotate onto `target`: a numeric matrix (or data
  frame) with one row per sample and one column per axis, such as from
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md),
  [`nmds()`](https://cmmr.github.io/mieco/reference/nmds.md),
  [`pca()`](https://cmmr.github.io/mieco/reference/pca.md), or
  [`umap()`](https://cmmr.github.io/mieco/reference/umap.md); or a
  `dist` object, such as from
  [`beta_div()`](https://cmmr.github.io/mieco/reference/beta_div.md),
  which is first ordinated with
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md).

- target:

  The ordination that `ord` is fitted to, in any of the forms `ord`
  takes. When both `ord` and `target` have sample (row) names,
  `target`'s rows are matched to `ord`'s by name; otherwise they must be
  in the same order.

- axes:

  Which axes (columns) of `ord` and `target` to use: whole numbers, as
  in [`envfit()`](https://cmmr.github.io/mieco/reference/envfit.md).
  When one of the two has fewer columns than asked for, it is padded
  with columns of zeros, as in `vegan::procrustes()`. Default: `NULL`,
  the first `min(ncol(ord), ncol(target))` axes.

- n_axes:

  When `ord` or `target` is a `dist` object, the number of PCoA axes to
  compute from it, as in
  [`pcoa()`](https://cmmr.github.io/mieco/reference/pcoa.md). Ignored
  otherwise. Default: `3`.

- permutations:

  The number of permutations. Default: `999`. Alternatively, a matrix
  with one permutation of `1:n` per row, as from
  `permute::shuffleSet()`, to use instead of random ones.

- strata:

  Permute samples only within these groups (blocks), for designs such as
  repeated measures: a vector with one value per sample, matched to
  `ord`'s samples by name when it has names, otherwise in the same
  order. Default: `NULL` (free permutation).

- seed:

  An integer seed for the random permutations. The same seed gives the
  same p-values. Default: `0`

- p_adjust:

  With `split`, how to adjust the levels' p-values: any method of
  [`stats::p.adjust()`](https://rdrr.io/r/stats/p.adjust.html). Giving
  it without `split` is an error. Default: `'holm'`.

- data:

  Only for `split`: a data frame of sample metadata with the column that
  it names, whose rows are matched to the samples by row name (else in
  their order).

- split:

  To test the agreement separately within each level of a column of
  `data` (each body site, say), on that level's samples alone: its name,
  or one value per sample. Give distances, which are ordinated within
  each level; an ordination of all the samples is divided as it is. The
  result is then a row per level, and a chart of them. See "Splitting"
  below, and
  [mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md).
  `NULL` (the default) for one analysis of all the samples.

- split_adjust:

  With `split`: `'all'` (the default) adjusts the p-values by `p_adjust`
  over all the levels together, `'level'` within each level alone.

- cpus:

  How many parallel processing threads should be used. The default,
  [`n_cpus()`](https://cmmr.github.io/mieco/reference/n_cpus.md), is the
  CPU cores this R process may use, within any limits set on it. Results
  are the same for any `cpus`.

## Value

A list, a mieco result of kind `c("procrustes_test", "test")` (see
[mieco_kinds](https://cmmr.github.io/mieco/reference/mieco_kinds.md)),
with:

- `statistic`: The symmetric Procrustes correlation, `c(r = ...)`:
  \\\sqrt{1 - m^2}\\. `vegan::protest()`'s `t0`.

- `p_value`: The permutation p-value: the proportion of permutations,
  counting the observed one, with \\r\\ at least as large.

- `z`: The standardized effect size, `(r - mean(r_perm)) / sd(r_perm)`.

- `n_perm`: The number of permutations.

- `ss`: The symmetric Procrustes sum of squares, \\m^2\\.
  `vegan::protest()`'s `ss`.

- `n`: The number of samples.

- `n_axes`: The number of axes compared (after any zero-padding).

- `procrustes`: The fit:
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md)'s
  result (an ordination), with `symmetric = TRUE`, which
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  draws.

- `permutation`: How samples were permuted: `'free'`, `'within strata'`,
  or `'supplied matrix'`.

Attribute `r_perm` is a vector of the statistics of the permutations, as
`vegan::protest()`'s `t`.
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
main results as one row.

## Details

**Method**

Both configurations are centred and scaled to unit sum of squares. The
rows of `ord` are then permuted, and the symmetric Procrustes
correlation recomputed: the sum of the singular values of the \\k \times
k\\ cross-product of the two. The p-value is \\(1 + \\\\r\_{perm} \ge
r\\) / (1 + permutations)\\, where, as in vegan, permuted statistics
within `sqrt(.Machine$double.eps)` of the observed one count as ties.

The test is the same whichever of `ord` and `target` is permuted, and,
because the statistic is symmetric, whichever is rotated.

**Speed and reproducibility**

Each permutation is one pass over the samples, \\O(n k^2)\\, and a \\k
\times k\\ singular value decomposition; permutations run in parallel.
They come from `seed`, not from R's random number generator, so p-values
are identical from run to run and for any number of `cpus`, and agree
with `vegan::protest()`'s exactly when the same `permutations` matrix is
given to both.

**Differences from vegan::protest()**

- The name: `procrustes_test()`, not `protest()`, so that it sorts
  beside
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md).

- The argument order, as for
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md):
  `procrustes_test(ord, target)` is `vegan::protest(target, ord)`. The
  statistic and p-value are the same either way round.

- The default `axes`, as for
  [`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md).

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

Jackson, D. A. (1995). PROTEST: a PROcrustean Randomization TEST of
community environment concordance. *Ecoscience*, 2(3), 297-303.
[doi:10.1080/11956860.1995.11682297](https://doi.org/10.1080/11956860.1995.11682297)

Peres-Neto, P. R., & Jackson, D. A. (2001). How well do multivariate
data sets match? The advantages of a Procrustean superimposition
approach over the Mantel test. *Oecologia*, 129(2), 169-178.
[doi:10.1007/s004420100720](https://doi.org/10.1007/s004420100720)

## See also

[`procrustes()`](https://cmmr.github.io/mieco/reference/procrustes.md),
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md)

## Examples

``` r
    # 30 samples along a gradient that favours some genera at one end
    # and others at the other.
    set.seed(1)
    grad   <- seq(-2, 2, length.out = 30)
    counts <- sapply(1:20, function (j) rpois(30, 5 * exp(grad * (j - 10.5) / 5)))
    rownames(counts) <- paste0('S', 1:30)

    bc <- pcoa(bray(counts), n_axes = 2)
    jc <- pcoa(jaccard(counts), n_axes = 2)

    # Do the Bray-Curtis and Jaccard PCoAs agree?
    res <- procrustes_test(jc, bc)
    res
#> Procrustes randomization test (PROTEST)
#> 
#> r = 0.7103, p = 0.001, z = 6.156
#> Permutations: 999 (free)
#> 
#> Symmetric Procrustes sum of squares (m^2): 0.4955
#> Samples: 30, axes: 2
    plot(res)
#> Plotting with plot_scatter(). Also available for this object: plot_null().

    plot(res, type = 'null')

```

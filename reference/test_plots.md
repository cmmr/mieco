# Plots of a Permutation Test

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
permutation test result draws
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
the permutation distribution of its statistic with the observed value
marked: for
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
[`anosim()`](https://cmmr.github.io/mieco/reference/anosim.md),
[`mantel()`](https://cmmr.github.io/mieco/reference/mantel.md),
[`mantel_partial()`](https://cmmr.github.io/mieco/reference/mantel_partial.md),
[`moran_i()`](https://cmmr.github.io/mieco/reference/moran_i.md),
[`dist_test()`](https://cmmr.github.io/mieco/reference/dist_test.md) and
[`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md).
Some tests have other plots:

## Value

`x`, invisibly.

## Details

- [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md) and
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md):
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  by default, a bar for each group;
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  is also available.

- [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md):
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  by default, the Procrustes fit drawn as an ordination;
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  is also available.

- [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md):
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  a bar for each distance matrix, and
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  The default is
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for one distance matrix tested by permutation, else
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
needs a test run with `permutations` above 0: a test run without lists
only its other plots (in `attr(x, ".mieco")$plots`, see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)). Nothing is
recomputed: the plots are made from the stored results.

A result made with `split`
([mieco_split](https://cmmr.github.io/mieco/reference/mieco_split.md))
has
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default: see **Split results**.

The title is the test's title (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)): its name, and
the metric of the distances it tested, as printed. The subtitle is its
statistic, p-value and standardized effect size \\z\\, as printed; for
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
the caption gives the number of permutations and how they were made.

- [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a histogram of the statistic in each permutation (the `f_perm`,
  `r_perm` or `delta_perm` attribute), with a line at the observed
  statistic. The p-value is the proportion of permutations, with the
  observed one, at least as extreme as the observed statistic. For
  [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md), the
  permuted `Q` (one distance matrix) or the permuted smallest p-values
  (the permutation omnibus test, `min_p_perm`).

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for [`mrpp()`](https://cmmr.github.io/mieco/reference/mrpp.md): the
  mean within-group distance of each group (`class_delta`), with lines
  at the observed \\\delta\\ (their weighted mean) and the \\\delta\\
  expected by chance (`expected_delta`, the mean of all distances).

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for
  [`permdisp()`](https://cmmr.github.io/mieco/reference/permdisp.md):
  each group's mean distance to its centroid or median (`dispersions`).

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md):
  the symmetric Procrustes rotation it tested (its `procrustes` field),
  with an arrow from each sample to the target ordination.

- [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  for [`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md):
  \\-\log\_{10}\\ of each distance matrix's p-value (its `kernels`
  table), with a dashed line at p = 0.05 and, for several, a line at the
  omnibus p-value.

## Split results

[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
of a distance test,
[`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md)
or [`coinertia()`](https://cmmr.github.io/mieco/reference/coinertia.md)
made with `split` draws a row per level: a dot at its effect size,
filled when its p-value (adjusted over the levels, unless
`split_adjust = "level"`) is at most 0.05; behind it, in grey, the range
of 95% of its permutations, those that a test at 5% doesn't reject; and
at the right the level's number of samples and its p-value. A level that
couldn't be tested has the reason in place of the dot. The effect size
is \\R^2\\ for
[`permanova()`](https://cmmr.github.io/mieco/reference/permanova.md),
ANOSIM's \\R\\, MRPP's \\A\\, the Mantel correlation, the Procrustes
\\r\\, the RV coefficient, and PERMDISP's \\F\\;
[`mirkat()`](https://cmmr.github.io/mieco/reference/mirkat.md), whose
statistic has no scale to compare levels by, shows \\-\log\_{10}\\ of
the p-value. It takes `panels` (which levels to draw), `max_panels` (at
most how many; default 50), and
[`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)'s
arguments, `col`, `pch` and `cex` for the dots.

[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draw a panel per level.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `groups`, `data`, `axes`, `legend`, `col`, `pch`, `ellipses`,
  `conf_level`, `hulls`, `spiders`, `fill`: As for an ordination (see
  [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)), for
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md).

- `target`: Whether to draw an arrow from each sample to its place in
  the target ordination, for
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  of
  [`procrustes_test()`](https://cmmr.github.io/mieco/reference/procrustes_test.md).
  Default: `TRUE`.

- `...`: passed on to the plotting function:
  [`graphics::hist()`](https://rdrr.io/r/graphics/hist.html) for
  [`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html) for
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  and the ordination plot (see
  [ord_plots](https://cmmr.github.io/mieco/reference/ord_plots.md)) for
  [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).
  Such as `main`, `sub`, `xlab`, `col` or `breaks`; they replace the
  defaults made from `x`.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    dm <- bray(iris[, 1:4])

    # The pseudo-F of each permutation, and the observed F.
    res <- permanova(dm, 'Species', iris, permutations = 199)
    plot(res)


    # MRPP: each species' mean within-group distance.
    res <- mrpp(dm, 'Species', iris, permutations = 199)
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_null().

    plot(res, type = 'null')


    # PERMDISP: the dispersion of each species.
    plot_bar(permdisp(dm, 'Species', iris, permutations = 199))
#> Warning: Some squared distances to group centres are negative, and were set to 0.


    # A test in each half of the samples: a row for each.
    plot(permanova(dm, 'Species', iris, permutations = 199, split = rep(c('odd', 'even'), 75)))
#> Plotting with plot_dotchart(). Also available for this object: plot_null().


    # PROTEST: the Procrustes fit of two ordinations.
    res <- procrustes_test(pcoa(dm, n_axes = 2), pca(iris[, 1:4], n_axes = 2))
    plot(res)
#> Plotting with plot_scatter(). Also available for this object: plot_null().
```

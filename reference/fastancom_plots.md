# Plots of fastANCOM Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)
result calls
[`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available (see
[da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md) for
what they share).

## Value

`x`, invisibly.

## Details

Views of a
[`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)
result for one comparison, with the features declared differentially
abundant (`reject = TRUE`) highlighted:

- [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a dot chart of the features' \\W\\, those with the largest at the top,
  with a dashed line at the smallest \\W\\ that is rejected (the
  `cutoff` attribute).

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the adjusted p-value.

- [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the mean log2 abundance.

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold changes and their confidence intervals of the
  `n_features` most significant features.

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  every feature's log2 fold change, sorted.

Log fold changes are in log2, against the reference set (see
[`fastancom()`](https://cmmr.github.io/mieco/reference/fastancom.md)).
In the volcano plot, the y axis is \\-\log\_{10}\\ of `p_adjusted`, with
a dashed line at `alpha`; fastANCOM's decisions come from \\W\\, so the
highlighted features needn't be those above the line. The forest plot's
bars are \\\mathrm{log2\\fc} \pm q\\\mathrm{se}\\, with \\q\\ the \\(1 +
\\`conf_level`\\)/2\\ quantile of the t distribution with the result's
`dof`, not adjusted for testing many features.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: Which comparison to plot, as named in the result's
  `covariate` column. Defaults to the global test of the term of
  interest when there is one, else to its first column.

- `labels`: How many of the differentially abundant features to name (in
  the volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

- `n_features`: For
  [`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many features to show, those with the largest \\W\\; for
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  those with the smallest adjusted p-values. Default `30`; `Inf` for
  all.

- `conf_level`: For
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the confidence level of the intervals. Default `0.95`.

- `numerator`, `denominator`: For
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the features to highlight as the numerator (red) and denominator
  (blue) of a log ratio (see
  [da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)).

- `...`: Passed on to
  [`graphics::dotchart()`](https://rdrr.io/r/graphics/dotchart.html)
  ([`plot_dotchart()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  or
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub`, `xlab` or `cex`.

## Rank plots

A rank plot
([`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
draws every feature as a bar from 0 to its effect, sorted from the
smallest at the left to the largest at the right (ties in the result's
order), as Qurro's rank plot does (Fedarko et al. 2020,
[doi:10.1093/nargab/lqaa023](https://doi.org/10.1093/nargab/lqaa023) ).
With relative abundances, every feature's effect is known only up to a
shift shared by all of them, the unknown change in the total (Morton et
al. 2019,
[doi:10.1038/s41467-019-10656-5](https://doi.org/10.1038/s41467-019-10656-5)
): the ranking is what the data show, and the log ratio of features from
its two ends can be read without knowing the total. Pick them with
[`log_ratio_features()`](https://cmmr.github.io/mieco/reference/log_ratio_features.md),
show where they sit with `numerator` and `denominator`, and plot their
log ratio sample by sample with
[`plot_log_ratio()`](https://cmmr.github.io/mieco/reference/mieco_plots.md).

Without `numerator` or `denominator`, the differentially abundant
features (`reject = TRUE`) are drawn dark and the others light; with
them, the numerator's bars are red and the denominator's blue, with a
legend. The `labels` highlighted features with the largest effects are
named. Features with no estimate (`NaN`) are left out and counted in the
caption; for a model result, the bars are `covariate`'s effects.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    set.seed(1)
    x <- matrix(rpois(20 * 40, 40), 20, 40)
    x[11:20, 1:4] <- x[11:20, 1:4] * 5
    res <- fastancom(x, groups = rep(c('a', 'b'), each = 10))
    plot(res)
#> Plotting with plot_dotchart(). Also available for this object: plot_volcano(), plot_ma(), plot_forest(), plot_rank().

    plot(res, type = 'volcano')

    plot(res, type = 'forest', n_features = 10)
```

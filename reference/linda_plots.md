# Plots of LinDA Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`linda()`](https://cmmr.github.io/mieco/reference/linda.md) result
draws
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_effect()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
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

Views of a [`linda()`](https://cmmr.github.io/mieco/reference/linda.md)
result for one covariate, each feature a point (or a row), with the
features declared differentially abundant (`reject = TRUE`) highlighted
and the most significant of them named:

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the adjusted p-value.

- [`plot_effect()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the residual standard deviation (for a
  two-level comparison).

- [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the mean clr abundance.

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold changes and their confidence intervals of the
  `n_features` most significant features.

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  every feature's log2 fold change, sorted (see **Rank plots**).

Log fold changes are in log2, as LinDA estimates them (the result's
`log_base`), bias-corrected.

- **Volcano plot.** The y axis is \\-\log\_{10}\\ of `p_adjusted` (an
  adjusted p-value of 0 is drawn at the smallest positive double), with
  a dashed line at `alpha`.

- **Effect plot.** The x axis is the feature's residual standard
  deviation (the `resid_sd` attribute, log2); the dashed lines are \\y =
  \pm x\\. Only for a covariate whose design column is 0 or 1 (a
  factor's level against its reference).

- **MA plot.** The x axis is the feature's mean centred log2 ratio (the
  `mean` attribute).

- **Forest plot.** Bars over \\\mathrm{log2\\fc} \pm q\\\mathrm{se}\\,
  with \\q\\ the \\(1 + \\`conf_level`\\)/2\\ quantile of the t
  distribution with `dof` degrees of freedom, as the p-values; they
  aren't adjusted for testing many features.

Features whose values are `NaN` are left out. The subtitle names the
covariate and counts the features rejected.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: Which covariate's log2 fold changes to plot, as named in
  the result's `covariate` column (such as `"statusmoderate"` or
  `"age"`). Defaults to the first column of the term of interest (the
  `term` attribute), or else to the first covariate.

- `labels`: How many of the differentially abundant features to name (in
  the volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

- `n_features`: For
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many features to show, those with the smallest adjusted p-values
  (ties in the table's order). Default `30`; `Inf` for all.

- `conf_level`: For
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the confidence level of the intervals. Default `0.95`.

- `numerator`, `denominator`: For
  [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the features to highlight as the numerator (red) and denominator
  (blue) of a log ratio (see
  [da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md)).

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub`, `xlab`, `xlim` or `cex`.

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
    x <- matrix(rpois(20 * 30, 40), 20, 30)
    x[11:20, 1:3] <- x[11:20, 1:3] * 5
    res <- linda(x, groups = rep(c('a', 'b'), each = 10))
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_effect(), plot_ma(), plot_forest(), plot_rank().

    plot(res, type = 'effect')

    plot(res, type = 'forest', n_features = 10)

    plot(res, type = 'rank', numerator = 1:3)
```

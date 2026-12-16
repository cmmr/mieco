# Plots of MaAsLin 2 Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md)
result draws
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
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
[`maaslin2()`](https://cmmr.github.io/mieco/reference/maaslin2.md)
result for one covariate, each feature a point (or a row), with the
features rejected highlighted and the most significant of them named:

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the coefficient against its adjusted p-value.

- [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the coefficient against the feature's mean transformed abundance.

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the coefficients and their confidence intervals of the `n_features`
  most significant features.

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  every feature's coefficient, sorted (see **Rank plots**).

Coefficients are in the units of the result's `norm` and `transform`
(log2 by default, its `log_base`).

- **Volcano plot.** The y axis is \\-\log\_{10}\\ of the adjusted
  p-value (0 is drawn at the smallest positive double), with a dashed
  line at `alpha`.

- **MA plot.** The x axis is the feature's mean transformed abundance
  (the `mean` attribute).

- **Forest plot.** Bars over \\\mathrm{coef} \pm q\\\mathrm{se}\\, with
  \\q\\ the \\(1 + \\`conf_level`\\)/2\\ quantile of the t distribution
  with `dof` degrees of freedom; they aren't adjusted for testing many
  features.

Features whose values are `NaN` (those filtered out, among others) are
left out. The subtitle names the covariate and counts the features
rejected.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: Which covariate to plot, as named in the result's
  `covariate` column (such as `"statusmoderate"` or `"age"`). Defaults
  to the first column of the term of interest (the `term` attribute), or
  else to the first covariate.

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
    x <- matrix(rpois(30 * 25, 10) * rbinom(30 * 25, 1, 0.7), 30, 25)
    x[16:30, 1:3] <- x[16:30, 1:3] * 6
    res <- maaslin2(x, groups = rep(c('a', 'b'), each = 15))
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_ma(), plot_forest(), plot_rank().

    plot(res, type = 'ma')

    plot(res, type = 'forest', n_features = 10)

    plot(res, type = 'rank', numerator = 1:3)
```

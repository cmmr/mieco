# Plots of radEmu Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`rademu()`](https://cmmr.github.io/mieco/reference/rademu.md) result
draws
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) and
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available (see
[da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md) for
what each shows):

## Value

`x`, invisibly.

## Details

- [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log fold differences and their robust Wald confidence intervals
  (at the result's `conf_level`) of the `n_features` features with the
  smallest adjusted p-values.

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each feature's log fold difference against its adjusted p-value.

- [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log fold difference against the feature's mean relative abundance
  (log10).

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  every feature's log fold difference, sorted.

The differences are natural logs, relative to the typical feature (0:
the smoothed median of the covariate's coefficients). The decisions are
the score tests', so an interval can leave out 0 without a rejection,
and the other way round.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: Which covariate's coefficients to plot, as named in the
  result's `covariate` column. Defaults to the first column of the term
  of interest (the `term` attribute), or else to the first covariate;
  the first that was tested, if `score_tests` left that one out. A
  covariate that wasn't tested has no volcano plot (an error says so):
  the others show its estimates.

- `labels`: How many of the differentially abundant features to name (in
  the volcano and MA plots), those with the smallest adjusted p-values.
  In the rank plot, the highlighted features with the largest effects.
  Default `10`; `0` for none.

- `n_features`: For
  [`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  how many features to show, those with the smallest adjusted p-values,
  or for a covariate that wasn't tested, the largest estimates for their
  standard errors. Default `30`; `Inf` for all.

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
    n  <- 20
    mu <- matrix(rep(exp(rnorm(25, 2)), each = n), n, 25)
    mu[11:20, 1:3] <- mu[11:20, 1:3] * 5
    x   <- matrix(rnbinom(n * 25, mu = mu, size = 2), n, 25)
    res <- rademu(x, groups = rep(c('a', 'b'), each = 10), cpus = 1)
    plot(res)
#> Plotting with plot_forest(). Also available for this object: plot_volcano(), plot_ma(), plot_rank().

    plot(res, type = 'volcano')
```

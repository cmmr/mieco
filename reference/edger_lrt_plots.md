# Plots of edgeR Likelihood-Ratio and Exact Test Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`edger_lrt()`](https://cmmr.github.io/mieco/reference/edger_lrt.md) or
[`edger_exact()`](https://cmmr.github.io/mieco/reference/edger_lrt.md)
result draws
[`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
and
[`plot_dispersion()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
are also available (see
[da_plots](https://cmmr.github.io/mieco/reference/da_ttest_plots.md) for
what they share):

## Value

`x`, invisibly.

## Details

- [`plot_volcano()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the adjusted p-value.

- [`plot_ma()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the log2 fold change against the feature's average log2 counts per
  million (edgeR's `plotMD()`).

- [`plot_rank()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  every feature's log2 fold change, sorted.

- [`plot_dispersion()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  edgeR's `plotBCV()`: the biological coefficient of variation (the
  square root of the dispersion) of each feature (tagwise), the trend
  and the common value, against the average log CPM.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `covariate`: Which covariate's log fold changes to plot, as named in
  the result's `covariate` column. Defaults to the first column of the
  term of interest (the `term` attribute), or else to the first
  covariate.

- `labels`: How many of the differentially abundant features to name (in
  the volcano, effect and MA plots), those with the smallest adjusted
  p-values. In the rank plot, the highlighted features with the largest
  effects. Default `10`; `0` for none.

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
    mu  <- exp(runif(80, 1, 6))
    x   <- matrix(rnbinom(12 * 80, mu = rep(mu, each = 12), size = 2), 12, 80)
    x[7:12, 1:6] <- x[7:12, 1:6] * 4
    res <- edger_exact(x, groups = rep(c('a', 'b'), each = 6), cpus = 1)
    plot(res)
#> Plotting with plot_volcano(). Also available for this object: plot_ma(), plot_rank(), plot_dispersion().

    plot_dispersion(res)
```

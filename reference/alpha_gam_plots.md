# Plots of Generalized Additive Models of Alpha Diversity

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md)
result draws one metric:
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the default, when the model has a numeric variable), the fitted curves
with their confidence bands over the samples' values; or, as for
[`alpha_lm()`](https://cmmr.github.io/mieco/reference/alpha_wilcoxon.md)
([alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md)),
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the values by group),
[`plot_forest()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the pairs' differences and intervals, with `pairwise = TRUE`) or
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(the values against a numeric term of interest). Nothing is refitted:
the plot is drawn from the result.

## Value

`x`, invisibly.

## Details

[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the samples' values as points (coloured by group when the term of
interest is categorical), each group's fitted curve as a line, and its
confidence band (the result's `conf_level`) shaded. The subtitle gives
the deviance explained and the adjusted R-squared; the caption says what
the bands are, and which variables were held fixed or averaged over.
Random effects are left out of the curves, so a subject's values may sit
above or below them.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `metric`: which metric to plot, for a result of several: a column name
  of the tested `x`, or its number. Default: the first.

- `p_max`:
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  only, as for
  [alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md).
  Default: `0.05`.

- `letters`:
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  only, as for
  [alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md).
  Default: `FALSE`.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  (or [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html)),
  such as `main`, `sub`, `xlab`, `ylab`, `col` (the groups' colours) or
  `ylim`; they replace the defaults made from `x`. `caption` adds a note
  under the plot.

## See also

[`alpha_gam()`](https://cmmr.github.io/mieco/reference/alpha_gam.md),
[alpha_test_plots](https://cmmr.github.io/mieco/reference/alpha_test_plots.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    d <- data.frame(day = rep(0:20, 4), group = rep(c('a', 'b'), each = 42))
    d$shannon <- 2 + sin(d$day / 4) * (d$group == 'b') + rnorm(84) / 4
    res <- alpha_gam(d$shannon, ~ group + s(day, by = group), d, term = 'group')
    plot(res)
#> Plotting with plot_curve(). Also available for this object: plot_box().

    plot_box(res)
```

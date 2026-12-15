# Plots of Power

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md),
[`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md)
or
[`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the power against the number of samples per group (or in all, for
unequal sizes), one line per metric, with the confidence band of
simulated power, a dashed line at `alpha` (the power when there is no
effect), and, when a target `power` was given, a line at it with the
required size marked.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `legend`: where to put the legend of metrics, outside the plot:
  `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for
  none.

- `col`: colours of the lines, one per metric. Default: the Okabe-Ito
  palette (see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)).

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub`, `xlab` or `ylim`.

## See also

[`permanova_power()`](https://cmmr.github.io/mieco/reference/permanova_power.md),
[`alpha_power()`](https://cmmr.github.io/mieco/reference/alpha_power.md),
[`composition_power()`](https://cmmr.github.io/mieco/reference/composition_power.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    pwr <- alpha_power(effect_size = 0.5, power = 0.8)
#> test = alpha_ttest: there are 2 groups.
#> sizes = 2, 9, 16, 23, 30, 36, 43, 50, 57, 64: to a power of 0.8.
    plot(pwr)

    plot_curve(pwr, legend = NULL)
```

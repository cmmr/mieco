# Plots of Stochasticity Ratios

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md)
result draws
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
each group's ratio as a bar, with a dashed line at 0.5, the boundary
between more deterministic and more stochastic assembly. With bootstrap
values (`compare = TRUE`),
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
draws each group's bootstrap values as a box, with brackets for the
comparisons' adjusted p-values, as NST papers show them.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) or
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `type`: `'bar'` or `'box'`. Default: the first of the result's plots.

- `index`: The ratio to draw: `'nst'`, `'mst'` or `'st'`. Default:
  `'nst'`.

- `col`: The bars' colour (bar plot). Default: grey.

- `p_max`: In the box plot, brackets are drawn for the comparisons whose
  adjusted p-value is at most this. Default: `0.05`.

- `...`: Passed on to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html) or
  [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html):
  `main`, `ylab`, `ylim`, and so on.

## See also

[`stochasticity_ratio()`](https://cmmr.github.io/mieco/reference/stochasticity_ratio.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(12 * 30, 4), 12, 30)
    counts[1:6, 1:5] <- counts[1:6, 1:5] + 40
    res <- stochasticity_ratio(counts, rep(c('a', 'b'), each = 6),
                               n_draws = 100, n_bootstraps = 99)
    plot(res)
#> Plotting with plot_bar(). Also available for this object: plot_box().

    plot_bar(res, index = 'mst')

    plot_box(res)
```

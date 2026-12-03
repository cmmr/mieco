# Plots of Forward Selections

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
result calls
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the cumulative adjusted \\R^2\\ as
[`forward_select()`](https://cmmr.github.io/mieco/reference/forward_select.md)
added each variable, with a dashed line at that of the global model (all
candidates together), and the next best variable, which was not added,
as an open point.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `ylab`, `ylim` or `col`.

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md)

## Examples

``` r
    fs <- forward_select(
      iris[, 3:4], ~ Species + Sepal.Length + Sepal.Width, iris,
      norm = 'hellinger', permutations = 99 )
    plot(fs)
```

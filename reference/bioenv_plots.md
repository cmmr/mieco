# Plots of BIO-ENV Results

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`bioenv()`](https://cmmr.github.io/mieco/reference/bioenv.md) result
calls
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the correlation of the best subset of variables of each size with the
distances, with the best subset overall circled and named in the
subtitle.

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
    res <- bioenv(bray(iris[, 1:4]), iris[, 1:4])
    plot(res)
```

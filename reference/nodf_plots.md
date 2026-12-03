# Plots of Nestedness

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md) or
[`weighted_nodf()`](https://cmmr.github.io/mieco/reference/nodf.md)
result draws
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
its only plot: the table packed for nestedness, samples (rows, top to
bottom) and features (columns, left to right) in the order NODF used,
sorted by decreasing fill with `order = TRUE`, the non-zero cells dark
(shaded by value for WNODF), as vegan's `plot.nestednodf()` draws it. A
nested table fills the top-left corner.

## Value

`x`, invisibly.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_heatmap()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `...`: passed to
  [`graphics::image()`](https://rdrr.io/r/graphics/image.html) (e.g.
  `main`, `col`).

## See also

[`nodf()`](https://cmmr.github.io/mieco/reference/nodf.md),
[`nodf_test()`](https://cmmr.github.io/mieco/reference/nodf_test.md)
(whose plot is
[`plot_null()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
see [test_plots](https://cmmr.github.io/mieco/reference/test_plots.md)),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    plot(nodf(ex_counts))

    plot_heatmap(weighted_nodf(ex_counts))
```

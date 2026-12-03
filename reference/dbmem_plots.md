# Plots of Moran's Eigenvector Maps

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md) result
calls
[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md): a
bar for each MEM's Moran's I.
[`plot_map()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
(`plot(x, type = "map")`) maps MEMs over the samples' coordinates, which
it needs as `coords`.

## Value

`x`, invisibly.

## Details

[`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
reads only attribute `moran_i` (bars are dark for positive values and
light for negative ones), so columns taken with `[` can't be drawn by
it. Maps of several MEMs share the device, in a grid of panels (restored
afterwards).

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `coords`: For
  [`plot_map()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  which needs it: the samples' coordinates, in the order of `x`'s rows,
  a matrix or data frame whose first two numeric columns are drawn as x
  and y. Each sample is a square, filled for positive values and open
  for negative ones, sized by its absolute value.

- `mems`: For
  [`plot_map()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  which MEMs to map, column numbers or names of `x`. Default: the first
  four (or fewer).

- `...`: Passed on to
  [`graphics::barplot()`](https://rdrr.io/r/graphics/barplot.html) (for
  [`plot_bar()`](https://cmmr.github.io/mieco/reference/mieco_plots.md))
  or [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html)
  (for each map of
  [`plot_map()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)),
  such as `main`, `col` or `cex`.

## See also

[`dbmem()`](https://cmmr.github.io/mieco/reference/dbmem.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    g   <- expand.grid(x = 1:10, y = 1:6)
    mem <- dbmem(g)
    plot(mem)
#> Plotting with plot_bar(). Also available for this object: plot_map().

    plot_map(mem, g, mems = 1:6)
```

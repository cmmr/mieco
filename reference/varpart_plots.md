# Plot of a Variation Partitioning

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md) result
draws
[`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
a Venn diagram with a circle (or, for four sets, an ellipse) for each
set of variables, the adjusted \\R^2\\ of each fraction in its region,
and that of the residuals below.

## Value

`x`, invisibly.

## Details

The regions are all the same size, whatever their fractions: their
values are written in them, not drawn to scale. Fractions shared by
several sets can be negative, when the sets explain more together than
the sum of what they explain apart. The fractions are the
`adj_r_squared` column of `x`, and its row names (`[a]`, `[b]`, ...)
follow the regions as in `vegan::showvarparts()`: `[a]` is the first
set's own fraction, `[b]` the second's, and so on.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_venn()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `digits`: The number of decimal places of the fractions. Default `2`.

- `col`: The sets' colours, one per set. Defaults to the Okabe-Ito
  palette (see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)).

- `...`: Passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `sub` or `cex`; and `caption`, which replaces the
  caption (what the fractions are, and the number of samples).

## See also

[`varpart()`](https://cmmr.github.io/mieco/reference/varpart.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    vp <- varpart(
      iris[, 3:4], species = ~ Species, sepal = ~ Sepal.Length + Sepal.Width,
      data = iris, norm = 'hellinger' )
    plot(vp)


    vp <- varpart(
      iris[, 3:4], species = ~ Species, length = ~ Sepal.Length,
      width = ~ Sepal.Width, data = iris, norm = 'hellinger' )
    plot_venn(vp, digits = 3)
```

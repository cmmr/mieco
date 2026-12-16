# Plots of Smooth Surfaces

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
result draws
[`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
the contours of a variable's fitted surface over the ordination's two
axes, labelled with their values. With `add = TRUE`, they go on top of
an ordination plot, such as `plot(ord)` (drawn on the same `axes`); with
`add = FALSE`, over the samples that were fitted.

## Value

`x`, invisibly.

## Details

The surface is drawn where
[`ord_surface()`](https://cmmr.github.io/mieco/reference/ord_surface.md)
predicted it: inside the samples' convex hull, unless it was fitted with
`hull = FALSE`. A surface that is flat (all its values equal, as when
`select = TRUE` shrinks a variable unrelated to the ordination to
nothing) has no contours, and the caption says so.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_contour()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `variable`: Which variable's surface to draw: its name, or its row
  number. Default `1`.

- `add`: Whether to add the contours to the current plot (`TRUE`), such
  as `plot(ord)` of the ordination that `x` was fitted to, or start a
  new one (`FALSE`, the default).

- `levels`: The values at which to draw contours. Default `NULL`: about
  `n_levels` round values over the surface's range, as
  [`graphics::contour()`](https://rdrr.io/r/graphics/contour.html)
  chooses them.

- `n_levels`: The number of contours to aim for when `levels` is not
  given (vegan's `nlevels`). Default `10`.

- `labels`: Whether to label the contours with their values. Default
  `TRUE`.

- `col`: The contours' colour. Default `"#D55E00"` (vermilion).

- `...`: The contours' `lwd`, `lty`, `labcex` (the labels' size, default
  0.6) and `method` (where labels go), as for
  [`graphics::contour()`](https://rdrr.io/r/graphics/contour.html). With
  `add = FALSE`, the others go to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `xlim`, `asp` or `cex`, and `sub` and
  `caption` replace the subtitle (the test of the surface) and the
  caption (the model).

## See also

[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md),
[`plot.mieco()`](https://cmmr.github.io/mieco/reference/plot.mieco.md),
[envfit_plots](https://cmmr.github.io/mieco/reference/envfit_plots.md)

## Examples

``` r
    ord <- pcoa(euclidean(iris[, 1:2]), n_axes = 2)

    if (requireNamespace('mgcv', quietly = TRUE)) {
      fit <- ord_surface(ord, c('Petal.Length', 'Petal.Width'), iris)

      plot(ord, 'Species', iris)
      plot(fit, add = TRUE, variable = 'Petal.Width')

      # On their own, over the samples.
      plot_contour(fit, variable = 2, n_levels = 5)
    }

```

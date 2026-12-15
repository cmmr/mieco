# Plots of Interpolated and Extrapolated Hill Numbers

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
one curve per sample (or group, for incidence data), rarefaction as a
solid line, extrapolation dashed, each sample's own size as a point,
with interval bands when `x` has them.

## Value

`x`, invisibly.

## Details

The titles are "Sample-size-based Rarefaction and Extrapolation",
"Sample Completeness Curves" and "Coverage-based Rarefaction and
Extrapolation"; the y axis is "Species richness" (\\q = 0\\), "Shannon
diversity" (\\q = 1\\) or "Simpson diversity" (\\q = 2\\), as in Chao et
al. (2014). The x axis is "Depth", or for incidence data "Number of
sampling units". The caption names the bands' confidence level.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `by`: what to draw: `"depth"` (the default; `"size"` too), the Hill
  number against depth (iNEXT's type 1); `"completeness"`, sample
  coverage against depth (type 2); or `"coverage"`, the Hill number
  against coverage (type 3). A prefix is enough.

- `q`: which order to draw, one of `x`'s. Default: the first.

- `samples`: which samples (or groups) to draw, by name or position.
  Default: all.

- `legend`: where to put the legend of samples (drawn for up to 10),
  outside the plot: `"right"` (the default) or `"bottom"`, or `NULL` (or
  `FALSE`) for none.

- `col`: the samples' colours, one per sample drawn. Default: the
  Okabe-Ito palette (see
  [mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)).

- `x_max`: the x axis's upper limit, in its own units (depth; coverage
  for `by = "coverage"`), so that the shallower samples' curves can be
  seen, not only the deepest sample's. Curves that go past it are cut at
  the plot's edge, and the y axis fits what is shown. Default: `NULL`,
  the largest x.

- `x_scale`: the x axis: `"linear"` (the default), `"log"` or `"sqrt"`
  (a square-root axis, labelled in x's units). Both spread out the low
  depths; on a log axis, x values of 0 are left out.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `xlab`, `ylab`, `xlim`, `ylim` or `log`.

## References

Chao, A., Gotelli, N. J., Hsieh, T. C., Sander, E. L., Ma, K. H.,
Colwell, R. K., & Ellison, A. M. (2014). Rarefaction and extrapolation
with Hill numbers: a framework for sampling and estimation in species
diversity studies. *Ecological Monographs*, 84, 45–67.
[doi:10.1890/13-0133.1](https://doi.org/10.1890/13-0133.1)

## See also

[`hill_extrapolation()`](https://cmmr.github.io/mieco/reference/hill_extrapolation.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    he <- hill_extrapolation(ex_counts, n_bootstraps = 10)
    plot(he)

    plot(he, q = 2, by = 'coverage')

    plot_curve(he, by = 'completeness', samples = c('Saliva', 'Stool'))
```

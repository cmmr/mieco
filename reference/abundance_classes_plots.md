# Plots of Abundance Classes

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md)
result draws
[`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available. Each point is a feature, coloured by its class (with
`rule = "mean"`, its pooled class); features absent from every sample
are not drawn.

## Value

`x`, invisibly.

## Details

- [`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the abundance-occupancy plot, each feature's occurrence (the share of
  samples it is present in) against its mean relative abundance (log
  scale), with dashed lines at the two thresholds. With the default
  rule, the thresholds apply to each sample's relative abundance, not to
  the mean, so a feature's place relative to the lines only hints at its
  class.

- [`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  each feature's largest relative abundance against its smallest (both
  on log scales, a zero at the left edge, marked 0), with dashed lines
  at the two thresholds on both axes. The lines split the plot into the
  six classes' regions.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `group`: for a result made with `groups`: which group to draw (a name
  or position). Default: the first.

- `legend`: where the legend goes, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none.

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `pch`, `cex` or `caption`. The axes of relative
  abundance are drawn in log10 units, labelled in percent: an `xlim` of
  `c(-4, -1)` runs from 0.01% to 10%.

## See also

[`abundance_classes()`](https://cmmr.github.io/mieco/reference/abundance_classes.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    res <- abundance_classes(ex_counts)
    plot(res)
#> Plotting with plot_occurrence(). Also available for this object: plot_scatter().

    plot_scatter(res)

```

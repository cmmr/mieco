# Plots of an Abundance-Occupancy Core

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md)
result draws
[`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default;
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
is also available:

## Value

`x`, invisibly.

## Details

- [`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the abundance-occupancy plot, each feature's occupancy against its
  mean relative abundance (log scale), the core filled. With `neutral`,
  a
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  fit of the same samples, the model's curve and its band are drawn too,
  and the core is coloured by the model's partition (above, within or
  below the band), as Shade & Stopnisek's figure. Features absent from
  every sample are not drawn.

- [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the share of the whole table's mean Bray-Curtis dissimilarity that the
  top \\k\\ features account for, against \\k\\, with dashed lines at
  the last increase of `increase` and at the elbow.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `neutral`: for
  [`plot_occurrence()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  a
  [`neutral_model()`](https://cmmr.github.io/mieco/reference/neutral_model.md)
  result made without `groups`, or `NULL` (the default) for none.

- `legend`: where the legend goes, outside the plot: `"right"` (the
  default) or `"bottom"`, or `NULL` (or `FALSE`) for none.

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main`, `pch`, `cex` or `xlim` (for
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
  `xlim = c(1, 100)` shows the first 100 ranks, as the script's figure).

## See also

[`core_occupancy()`](https://cmmr.github.io/mieco/reference/core_occupancy.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    p <- rgamma(80, 0.3); p <- p / sum(p)
    counts <- t(replicate(24, as.vector(rmultinom(1, 2000, rgamma(80, 20 * p)))))
    colnames(counts) <- sprintf('ASV%02d', 1:80)

    res <- core_occupancy(counts)
    plot(res)
#> Plotting with plot_occurrence(). Also available for this object: plot_curve().

    plot_curve(res)

    plot(res, neutral = neutral_model(counts))
#> Plotting with plot_occurrence(). Also available for this object: plot_curve().

```

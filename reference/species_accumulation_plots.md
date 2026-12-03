# Plots of Species Accumulation Curves and Pool Estimates

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
by default: richness against the number of samples, one line per group,
with a band of \\\pm\\ `ci` standard deviations (as vegan's
`plot.specaccum()`). For `method = "random"`,
[`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md) is
also available: boxplots of the orders' richness at each number of
samples. [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of a
[`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md)
result draws
[`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
one line per estimator (its mean over the orders) with its envelope.

## Value

`x`, invisibly.

## Details

The title is "Species Accumulation Curve" (or "Accumulated Species Pool
Estimates"); the caption names the accumulator, such as "Exact (expected
over all orders)" or "Random (100 orders)" (or the orders and the
envelopes' level). The axes are "Samples" and "Features".

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
the `plot_*()` function, after `x`:

- `ci`:
  [`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md)'s
  [`plot_curve()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
  the band's half-width, in standard deviations. Default: `2`; `0` draws
  no band.

- `group`: with groups: which group to draw (by name or position), for
  [`plot_box()`](https://cmmr.github.io/mieco/reference/mieco_plots.md)
  and for
  [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md).
  Default: the first.

- `estimators`: for
  [`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md):
  which estimators to draw. Default: all.

- `legend`: where to put the legend: a keyword for
  [`graphics::legend()`](https://rdrr.io/r/graphics/legend.html), such
  as `"bottomright"` (the default), or `NULL` for none.

- `col`: the lines' colours, one per group (or estimator). Defaults to
  [`grDevices::hcl.colors()`](https://rdrr.io/r/grDevices/palettes.html)'s
  `"Dark 3"` palette.

- `...`: passed on to
  [`graphics::plot.default()`](https://rdrr.io/r/graphics/plot.default.html)
  (or [`graphics::boxplot()`](https://rdrr.io/r/graphics/boxplot.html)),
  such as `main`, `sub`, `caption`, `xlab`, `ylab`, `xlim` or `ylim`.
  They replace the defaults made from `x`.

## See also

[`species_accumulation()`](https://cmmr.github.io/mieco/reference/species_accumulation.md),
[`species_pool_accumulation()`](https://cmmr.github.io/mieco/reference/species_pool.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    x   <- matrix(rpois(30 * 40, rep(rexp(40, 1/2), each = 30)), 30, 40)
    grp <- rep(c('A', 'B'), each = 15)

    plot(species_accumulation(x, groups = grp))

    plot(species_accumulation(x, 'random', permutations = 30), type = 'box')

    plot_curve(species_pool_accumulation(x, permutations = 30))
```

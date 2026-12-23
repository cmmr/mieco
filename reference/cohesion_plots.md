# Plots of Cohesion

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an
[`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md)
result draws
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md):
each sample's negative cohesion against its positive cohesion.

## Value

`x`, invisibly.

## Details

The title is the result's (see
[mieco](https://cmmr.github.io/mieco/reference/mieco.md)); the caption
gives the number of features.

## Arguments

Given to [`plot()`](https://rdrr.io/r/graphics/plot.default.html) or to
[`plot_scatter()`](https://cmmr.github.io/mieco/reference/mieco_plots.md),
after `x`:

- `groups`: optional, a vector with one value per sample (in the order
  of `x`), or with `data` the name of a column, that colours the points.
  Used only for drawing.

- `labels`: whether to label the points with the samples' names. Default
  `FALSE`.

- `data`: sample metadata, whose rows are matched to the samples by row
  name, for `groups` to name a column of. Default `NULL`.

- `legend`: where to put the legend of `groups`, outside the plot:
  `"right"` (the default) or `"bottom"`, or `NULL` (or `FALSE`) for
  none.

- `...`: passed on to
  [`graphics::plot()`](https://rdrr.io/r/graphics/plot.default.html),
  such as `main` or `pch`.

## See also

[`assoc_cohesion()`](https://cmmr.github.io/mieco/reference/assoc_cohesion.md),
[mieco_plots](https://cmmr.github.io/mieco/reference/mieco_plots.md)

## Examples

``` r
    set.seed(1)
    counts <- matrix(rpois(600, 20), 40, 15,
                     dimnames = list(NULL, paste0('OTU', 1:15)))
    coh <- assoc_cohesion(counts, n_draws = 20)
    plot(coh, groups = rep(c('a', 'b'), each = 20))

```
